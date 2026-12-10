// ============================================================
// STEP 1 (Elmer FEM version): DRIFT FIELD MAP on the RPCGrid mesh
//
// Drop-in replacement for step1_drift.cc: reads the Elmer drift solution
// (graphite = conductors, 0 V / +HV; produced by run_all.sh) and writes the
// same XYZ table, same columns, same loop order, same checks:
//
//   x y z Ex Ey Ez V active        (cm, V/cm, V)
//
// Output name: <prefix>_drift_field_XYZ.dat
//   prefix = "Elmer" by default; RPC_PREFIX=neBEM makes it a true drop-in.
// Environment:
//   RPC_ELMER_DIR=<dir>  folder with mesh_drift/, drift.result, dielectrics_drift.dat (default ".")
//   RPC_PREFIX=<name>    output-name prefix (default "Elmer")
// ============================================================
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

#include "Garfield/ComponentElmer.hh"
#include "Garfield/Medium.hh"

#include "RPCGrid.hh"

#define LOG(x) std::cout << x << std::endl

using namespace Garfield;
using namespace RPCGeom;

struct EFieldSample {
  double ex = 0., ey = 0., ez = 0., v = 0.;
  int status = 0;
};

static std::string envStr(const char* n, const char* def) {
  const char* s = std::getenv(n);
  return s ? s : def;
}

int main() {
  LOG("============================================================");
  LOG(" STEP 1 (Elmer FEM): DRIFT FIELD (graphite = CONDUCTOR)");
  LOG("============================================================");
  LOG("Detector: " << detectorX << " x " << detectorZ << " cm^2");

  const std::string dir = envStr("RPC_ELMER_DIR", "./");
  const std::string prefix = envStr("RPC_PREFIX", "Elmer");

  LOG("\n[1] Loading Elmer mesh and drift solution from " << dir << " ...");
  ComponentElmer cmp(dir + "/mesh_drift/mesh.header",
                     dir + "/mesh_drift/mesh.elements",
                     dir + "/mesh_drift/mesh.nodes",
                     dir + "/dielectrics_drift.dat",
                     dir + "/drift.result", "cm");
  if (!cmp.IsReady()) {
    LOG("ERROR: ComponentElmer initialisation failed (check the mesh/result files).");
    return 1;
  }

  // Only the dielectric constants matter for the map; no gas table is needed.
  // Status 0 (drift medium) and -5 (material without a medium) both carry a
  // valid field; anything else means the point is outside the mesh.
  auto rawE = [&](double x, double y, double z) -> EFieldSample {
    EFieldSample e;
    Medium* medium = nullptr;
    cmp.ElectricField(x, y, z, e.ex, e.ey, e.ez, e.v, medium, e.status);
    if (e.status != 0 && e.status != -5) {
      e.ex = e.ey = e.ez = e.v = std::nan("");
    }
    return e;
  };
  // Garfield's point-in-tetrahedron search can fail for points lying EXACTLY on an
  // element face (e.g. grid nodes on the outer face x = -5 or on the gas/spacer interface).
  // Retry with a tiny shift towards the detector centre; count how often this is needed.
  unsigned long long nRetry = 0;
  auto getE = [&](double x, double y, double z) -> EFieldSample {
    EFieldSample e = rawE(x, y, z);
    if (std::isfinite(e.ey)) return e;
    const double sx = (x > 0.) ? -1. : 1., sz = (z > 0.) ? -1. : 1.;
    for (const double d : {1.e-6, 1.e-5}) {
      const double sh[3][2] = {{sx, sz}, {sx, 0.}, {0., sz}};
      for (const auto& p : sh) {
        e = rawE(x + p[0] * d, y, z + p[1] * d);
        if (std::isfinite(e.ey)) { ++nRetry; return e; }
      }
    }
    return e;
  };

  // ---- sanity check: series-capacitor estimate in the gas ----
  {
    const double expectedEy = -HV / (dGas + 2.0 * dGlass / RPCGrid::epsGlass);
    const double pr = RPCGrid::probeAlong;
    const EFieldSample s = getE(pr, 0.0, pr);
    const double rel = std::abs(s.ey - expectedEy) / std::abs(expectedEy);

    LOG("\n[2] Gas-field check at (" << pr << ", 0, " << pr << ") cm:");
    LOG("  Ey (Elmer)    = " << s.ey << " V/cm");
    LOG("  Ey (expected) = " << expectedEy << " V/cm");
    LOG("  difference    = " << 100. * rel << " %");
    LOG("  V             = " << s.v << " V (expected about " << 0.5 * HV << ")");

    if (!std::isfinite(s.ey) || s.ey >= 0.) {
      LOG("ERROR: Ey is non-finite or has the wrong sign "
          "(top = +HV should give Ey < 0).");
      return 1;
    }
    if (rel > 0.05)
      LOG("  WARNING: more than 5 % from the series-capacitor estimate. "
          "Refine the Elmer mesh (hGas/hGlass in rpc.geo) before using this map.");
    else
      LOG("  Field agrees with the 1-D estimate.");
  }

  // ---- export ----
  using namespace RPCGrid;
  const std::string fieldMapFile = prefix + "_drift_field_XYZ.dat";
  std::ofstream fieldMap(fieldMapFile);
  if (!fieldMap.is_open()) {
    LOG("ERROR: could not create " << fieldMapFile);
    return 1;
  }
  fieldMap << "# Elmer FEM drift electric-field map\n";
  fieldMap << "# Format: XYZ\n";
  fieldMap << "# Columns: x[cm] y[cm] z[cm] Ex[V/cm] Ey[V/cm] Ez[V/cm] V[V] active[0/1]\n";
  fieldMap << "# XMIN = " << std::setprecision(12) << xmin
           << ", XMAX = " << xmax << ", NX = " << nx << "\n";
  fieldMap << "# YMIN = " << ymin << ", YMAX = " << ymax << ", NY = " << ny << "\n";
  fieldMap << "# ZMIN = " << zmin << ", ZMAX = " << zmax << ", NZ = " << nz << "\n";
  fieldMap << "# active=1 only for gas nodes; spacer footprints and "
              "non-finite results are 0.\n";
  fieldMap << std::scientific << std::setprecision(12);

  unsigned long long nWritten = 0, nActive = 0, nBad = 0;
  for (unsigned int ix = 0; ix < nx; ++ix) {
    const double x = node(xmin, xmax, nx, ix);
    for (unsigned int iy = 0; iy < ny; ++iy) {
      const double y = node(ymin, ymax, ny, iy);
      for (unsigned int iz = 0; iz < nz; ++iz) {
        const double z = node(zmin, zmax, nz, iz);

        bool active = inGasFootprint(x, z);
        EFieldSample e = getE(x, yEval(y), z);
        if (!std::isfinite(e.ex) || !std::isfinite(e.ey) ||
            !std::isfinite(e.ez) || !std::isfinite(e.v)) {
          active = false;
          ++nBad;
          e.ex = e.ey = e.ez = e.v = 0.;
        }
        fieldMap << x << " " << y << " " << z << " "
                 << e.ex << " " << e.ey << " " << e.ez << " "
                 << e.v << " " << (active ? 1 : 0) << "\n";
        ++nWritten;
        if (active) ++nActive;
      }
    }
  }
  fieldMap.close();

  LOG("\nField map exported: " << fieldMapFile);
  LOG("  Grid           = " << nx << " x " << ny << " x " << nz);
  LOG("  Points written = " << nWritten);
  LOG("  Active (gas)   = " << nActive);
  LOG("  Retried (node exactly on a mesh face) = " << nRetry);
  LOG("  Non-finite     = " << nBad << "  (must be 0)");
  LOG("\nSTEP 1 (Elmer) DRIFT FIELD COMPLETE");
  return nBad ? 1 : 0;
}
