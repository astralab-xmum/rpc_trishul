// ============================================================
// STEP 1: DRIFT FIELD (graphite = CONDUCTOR)
// (threads from RPC_THREADS; used by nebem/run_v2.sh drift)
//
// Geometry from RPCGeom.hh, mesh and constants from RPCGrid.hh.
//
// Drift-field boundary conditions:
//   bottom graphite = 0 V
//   top graphite    = +12000 V
//
// Expected gas field. The two 3 mm glass plates sit in series with the
// 2 mm gas, so the gas does NOT see 12000 V / 0.2 cm:
//
//   Ey = -HV / (dGas + 2 dGlass / eps_glass)
//      = -12000 / (0.2 + 0.6/7) = about -42000 V/cm
//
// The copper strips, mylar and honeycomb are NOT part of this solve
// (pickupInDriftSolve = false in the geometry header): the graphite
// electrodes screen the gas from them, and including them only injects
// numerical error into the gas field.
// ============================================================

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "Garfield/ComponentNeBem3d.hh"
#include "Garfield/GeometrySimple.hh"
#include "Garfield/Medium.hh"
#include "Garfield/MediumConductor.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/SolidBox.hh"

#include "RPCGrid.hh"

#define LOG(x) std::cout << x << std::endl

using namespace Garfield;
using namespace RPCGeom;

struct EFieldSample {
  double ex = 0., ey = 0., ez = 0., v = 0.;
  int status = 0;
};

int main() {

  LOG("============================================================");
  LOG(" STEP 1: DRIFT FIELD (graphite = CONDUCTOR)");
  LOG("============================================================");
  LOG("Detector: " << detectorX << " x " << detectorZ << " cm^2");

  // ---- 1. media ----
  LOG("\n[1] Creating media...");

  MediumMagboltz gas;
  gas.LoadGasFile(RPCGrid::gasFile());
  gas.LoadIonMobility(RPCGrid::ionFile());

  Medium glass;     glass.SetDielectricConstant(RPCGrid::epsGlass);
  Medium mylar;     mylar.SetDielectricConstant(RPCGrid::epsMylar);
  Medium honeycomb; honeycomb.SetDielectricConstant(RPCGrid::epsHoney);
  Medium spacer;    spacer.SetDielectricConstant(RPCGrid::epsSpacer);
  MediumConductor graphite;
  MediumConductor copper;

  // ---- 2. geometry ----
  LOG("\n[2] Building drift geometry (pickupInDriftSolve = "
      << (pickupInDriftSolve ? "true" : "false") << ")...");

  GeometrySimple geo;
  std::vector<SolidBox*> boxes;
  LayerY L;

  buildDriftGeometry(geo, gas, glass, honeycomb, mylar, spacer,
                     graphite, copper, L, boxes);
  LOG("  Solids: " << boxes.size());

  // ---- 3. sanity check of the stack ----
  // L.gasStart / L.gasEnd are ALREADY in world coordinates (they include
  // yShift), so they must not be passed through centredY() again.
  const double yGasLo  = L.gasStart;
  const double yGasHi  = L.gasEnd;
  const double yGasMid = 0.5 * (yGasLo + yGasHi);

  std::printf("  Gas in world coordinates = %.6f to %.6f cm (centre %.6f)\n",
              yGasLo, yGasHi, yGasMid);

  if (std::abs(yGasLo + 0.100) > 1.e-10 ||
      std::abs(yGasHi - 0.100) > 1.e-10 ||
      std::abs(yGasMid)        > 1.e-10) {
    std::fprintf(stderr, "ERROR: gas gap is not centred at y = 0.\n");
    return 1;
  }

  // ---- 4. neBEM solve ----
  const double elem = RPCGrid::envDouble("RPC_ELEM", 1.0);
  LOG("\n[3] Solving drift field with direct neBEM (FastVol OFF), "
      "target element size = " << elem << " cm...");

  ComponentNeBem3d nebem;
  nebem.SetGeometry(&geo);
  nebem.SetTargetElementSize(elem);
  nebem.SetNumberOfThreads(static_cast<int>(RPCGrid::envDouble("RPC_THREADS", 1.0)));
  nebem.SetFastVolOptions(0, 0, 0);
  nebem.SetStoreInvMatrix(0);
  nebem.SetReadInvMatrix(0);
  nebem.SetWtFldFastVolOptions(0, 0, 0, 0);

  if (!nebem.Initialise()) {
    LOG("ERROR: neBEM drift-field initialisation failed.");
    return 1;
  }
  LOG("  Direct neBEM drift-field solve completed.");

  auto getE = [&](double x, double y, double z) -> EFieldSample {
    EFieldSample e;
    Medium* medium = nullptr;
    nebem.ElectricField(x, y, z, e.ex, e.ey, e.ez, e.v, medium, e.status);
    return e;
  };

  // ---- 5. sanity check of the field in the gas ----
  // Sample away from the central spacer and the edges.
  {
    const double expectedEy = -HV / (dGas + 2.0 * dGlass / RPCGrid::epsGlass);
    const double pr = RPCGrid::probeAlong;
    const EFieldSample s = getE(pr, 0.0, pr);
    const double rel = std::abs(s.ey - expectedEy) / std::abs(expectedEy);

    LOG("\n[4] Gas-field check at (" << pr << ", 0, " << pr << ") cm:");
    LOG("  Ey (neBEM)    = " << s.ey << " V/cm");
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
          "Refine the mesh (RPC_ELEM) before using this map.");
    else
      LOG("  Field agrees with the 1-D estimate.");
  }

  // ---- 6. export field map ----
  // Regular XYZ grid for ComponentGrid:
  //   x y z Ex Ey Ez V active      (cm, V/cm, V)
  //   cmp.SetMesh(nx, ny, nz, xmin, xmax, ymin, ymax, zmin, zmax);
  //   cmp.LoadElectricField(file, "XYZ", true, true);
  using namespace RPCGrid;

  const std::string fieldMapFile = "neBEM_drift_field_XYZ.dat";
  std::ofstream fieldMap(fieldMapFile);
  if (!fieldMap.is_open()) {
    LOG("ERROR: could not create " << fieldMapFile);
    return 1;
  }

  fieldMap << "# Direct neBEM drift electric-field map; FastVol OFF\n";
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
        const EFieldSample e = getE(x, yEval(y), z);

        if (!std::isfinite(e.ex) || !std::isfinite(e.ey) ||
            !std::isfinite(e.ez) || !std::isfinite(e.v)) {
          active = false;
          ++nBad;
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
  LOG("  Non-finite     = " << nBad);

  LOG("\nSTEP 1 DRIFT FIELD COMPLETE");

  for (auto* b : boxes) delete b;
  return 0;
}
