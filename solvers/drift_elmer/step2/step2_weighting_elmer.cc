// ============================================================
// STEP 2 (Elmer FEM version): WEIGHTING-FIELD TABLES FOR ALL STRIPS
//
// Drop-in replacement for step2_weighting.cc. Each Elmer weighting solve
// has strip k at 1 V, every other strip (both planes) at 0 V and the
// graphite as an eps = 1 dielectric (done by run_all.sh). Its potential IS
// the weighting potential Vw, and E = -grad(Vw) is the weighting field in
// 1/cm -- the same trick the neBEM version uses.
//
// Output, one file per strip, on the SAME mesh as the drift map:
//   <prefix>_weighting_<plane>_strip<k>_XYZ.dat       (k = 1..nStrips)
//   columns: x y z Ewx Ewy Ewz Vw active              (cm, 1/cm, -)
//
// Usage (as step2_weighting):
//   ./step2_weighting_elmer                 all top strips
//   ./step2_weighting_elmer bottom          all bottom strips
//   ./step2_weighting_elmer both            top, then bottom
//   ./step2_weighting_elmer top 2           only top strip 2
// Environment:
//   RPC_ELMER_DIR=<dir>  folder with mesh_weight/, weight_*.result, dielectrics_weight.dat
//   RPC_PREFIX=<name>    output-name prefix (default "Elmer"; "neBEM" = drop-in)
// ============================================================
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "Garfield/ComponentElmer.hh"
#include "Garfield/Medium.hh"

#include "RPCGrid.hh"

#define LOG(x) std::cout << x << std::endl

using namespace Garfield;
using namespace RPCGeom;

constexpr bool kWriteActiveColumn = true;
constexpr double kProbeAlong = RPCGrid::probeAlong;

static std::string envStr(const char* n, const char* def) {
  const char* s = std::getenv(n);
  return s ? s : def;
}
static std::string planeName(const bool top) { return top ? "top" : "bottom"; }
static std::string stemOf(const bool top, const int strip0) {
  return planeName(top) + "_strip" + std::to_string(strip0 + 1);
}
// Elmer result label, e.g. TopStrip2 / BottomStrip1 (same labels as neBEM)
static std::string elmerLabel(const bool top, const int strip0) {
  return std::string(top ? "TopStrip" : "BottomStrip") + std::to_string(strip0 + 1);
}

static int solveOneStrip(const bool top, const int strip0) {
  using namespace RPCGrid;
  const std::string dir = envStr("RPC_ELMER_DIR", "./");
  const std::string prefix = envStr("RPC_PREFIX", "Elmer");
  const std::string stem = stemOf(top, strip0);

  LOG("\n============================================================");
  LOG(" WEIGHTING FIELD: " << stem << "  (1 V on this strip, Elmer FEM)");
  LOG("============================================================");

  ComponentElmer cmp(dir + "/mesh_weight/mesh.header",
                     dir + "/mesh_weight/mesh.elements",
                     dir + "/mesh_weight/mesh.nodes",
                     dir + "/dielectrics_weight.dat",
                     dir + "/weight_" + elmerLabel(top, strip0) + ".result", "cm");
  if (!cmp.IsReady()) {
    LOG("ERROR: ComponentElmer initialisation failed for " << stem);
    return 1;
  }

  auto rawW = [&](double x, double y, double z, double& wx, double& wy,
                  double& wz, double& vw, int& status) {
    Medium* medium = nullptr;
    cmp.ElectricField(x, y, z, wx, wy, wz, vw, medium, status);
    if (status != 0 && status != -5) wx = wy = wz = vw = std::nan("");
  };
  // Retry with a tiny shift towards the centre for nodes lying exactly on a mesh face.
  unsigned long long nRetry = 0;
  auto getW = [&](double x, double y, double z, double& wx, double& wy,
                  double& wz, double& vw, int& status) {
    rawW(x, y, z, wx, wy, wz, vw, status);
    if (std::isfinite(wy)) return;
    const double sx = (x > 0.) ? -1. : 1., sz = (z > 0.) ? -1. : 1.;
    for (const double d : {1.e-6, 1.e-5}) {
      const double sh[3][2] = {{sx, sz}, {sx, 0.}, {0., sz}};
      for (const auto& p : sh) {
        rawW(x + p[0] * d, y, z + p[1] * d, wx, wy, wz, vw, status);
        if (std::isfinite(wy)) { ++nRetry; return; }
      }
    }
  };

  const std::string file = prefix + "_weighting_" + stem + "_XYZ.dat";
  std::ofstream out(file);
  if (!out.is_open()) {
    LOG("ERROR: could not create " << file);
    return 1;
  }
  out << "# Elmer FEM weighting field, " << stem
      << ", 1 V on the strip, all other strips 0 V\n";
  out << "# Format: XYZ\n";
  out << "# Columns: x[cm] y[cm] z[cm] Ewx[1/cm] Ewy[1/cm] Ewz[1/cm] Vw[-]"
      << (kWriteActiveColumn ? " active[0/1]" : "") << "\n";
  out << "# XMIN = " << std::setprecision(12) << xmin
      << ", XMAX = " << xmax << ", NX = " << nx << "\n";
  out << "# YMIN = " << ymin << ", YMAX = " << ymax << ", NY = " << ny << "\n";
  out << "# ZMIN = " << zmin << ", ZMAX = " << zmax << ", NZ = " << nz << "\n";
  out << std::scientific << std::setprecision(12);

  unsigned long long nActive = 0, nBad = 0;
  double vMin = 1.e30, vMax = -1.e30;

  for (unsigned int ix = 0; ix < nx; ++ix) {
    const double x = node(xmin, xmax, nx, ix);
    for (unsigned int iy = 0; iy < ny; ++iy) {
      const double y = node(ymin, ymax, ny, iy);
      for (unsigned int iz = 0; iz < nz; ++iz) {
        const double z = node(zmin, zmax, nz, iz);

        double wx = 0., wy = 0., wz = 0., vw = 0.;
        int status = 0;
        getW(x, yEval(y), z, wx, wy, wz, vw, status);

        bool active = inGasFootprint(x, z);
        if (!std::isfinite(wx) || !std::isfinite(wy) ||
            !std::isfinite(wz) || !std::isfinite(vw)) {
          active = false;
          ++nBad;
          wx = wy = wz = vw = 0.;
        }
        if (active) {
          ++nActive;
          vMin = std::min(vMin, vw);
          vMax = std::max(vMax, vw);
        }
        out << x << " " << y << " " << z << " "
            << wx << " " << wy << " " << wz << " " << vw;
        if (kWriteActiveColumn) out << " " << (active ? 1 : 0);
        out << "\n";
      }
    }
  }
  out.close();

  LOG("  Wrote " << file);
  LOG("  Active gas nodes = " << nActive << ", non-finite = " << nBad
      << ", retried (on a mesh face) = " << nRetry);
  LOG("  Vw range in gas  = " << vMin << " to " << vMax << "   (must lie within [0, 1])");
  if (vMin < -0.02 || vMax > 1.02)
    LOG("  WARNING: weighting potential outside [0,1] by more than 2 % -- "
        "refine the Elmer weighting mesh (hGas, hGlass, hPick).");

  // probe above the centre of this strip, mid-gap
  const double px = top ? stripCenter(strip0) : kProbeAlong;
  const double pz = top ? kProbeAlong : stripCenter(strip0);
  double wx = 0., wy = 0., wz = 0., vw = 0.;
  int status = 0;
  getW(px, 0.0, pz, wx, wy, wz, vw, status);
  std::ofstream sum("wt_probe_" + prefix + "_" + stem + ".txt");
  sum << std::setprecision(12) << vw << " " << wx << " " << wy << " " << wz
      << " " << status << "\n";
  LOG("  Probe (" << px << ", 0, " << pz << "): Vw = " << vw << "  Ew = ("
                  << wx << ", " << wy << ", " << wz << ") 1/cm");
  return nBad ? 1 : 0;
}

static void summarise(const bool top) {
  const std::string prefix = envStr("RPC_PREFIX", "Elmer");
  LOG("\n------------------------------------------------------------");
  LOG(" SUMMARY (" << planeName(top) << " plane): Vw at mid-gap above each strip");
  LOG("------------------------------------------------------------");
  std::vector<double> vw(nStrips, std::nan(""));
  for (int i = 0; i < nStrips; ++i) {
    std::ifstream in("wt_probe_" + prefix + "_" + stemOf(top, i) + ".txt");
    double v = 0.;
    if (in >> v) vw[i] = v;
    LOG("  strip " << (i + 1) << ": Vw = " << vw[i]);
  }
  double worst = 0.;
  for (int i = 0; i < nStrips / 2; ++i) {
    const int j = nStrips - 1 - i;
    if (!std::isfinite(vw[i]) || !std::isfinite(vw[j])) continue;
    const double ref = 0.5 * (std::abs(vw[i]) + std::abs(vw[j]));
    if (ref > 0.) worst = std::max(worst, std::abs(vw[i] - vw[j]) / ref);
  }
  LOG("  Mirror symmetry (strip k vs " << nStrips + 1 << "-k): worst difference = "
      << 100. * worst << " %");
  if (worst > 0.05)
    LOG("  WARNING: mirror-symmetric geometry, so differences above a few % "
        "indicate a mesh problem.");
}

int main(int argc, char** argv) {
  const std::string planeArg = (argc > 1) ? argv[1] : "top";
  const std::string stripArg = (argc > 2) ? argv[2] : "all";

  std::vector<bool> planes;
  if (planeArg == "top")         planes = {true};
  else if (planeArg == "bottom") planes = {false};
  else if (planeArg == "both")   planes = {true, false};
  else {
    std::cerr << "usage: " << argv[0] << " [top|bottom|both] [strip 1.." << nStrips << "|all]\n";
    return 2;
  }

  if (stripArg != "all") {
    const int k = std::atoi(stripArg.c_str());
    if (k < 1 || k > nStrips || planes.size() != 1) {
      std::cerr << "a single strip needs plane = top or bottom and strip in 1.." << nStrips << "\n";
      return 2;
    }
    return solveOneStrip(planes[0], k - 1);
  }

  int nFailed = 0;
  for (const bool top : planes) {
    for (int i = 0; i < nStrips; ++i)
      if (solveOneStrip(top, i) != 0) { LOG("ERROR: " << stemOf(top, i) << " failed."); ++nFailed; }
    summarise(top);
  }
  LOG("\nSTEP 2 (Elmer) WEIGHTING FIELDS " << (nFailed ? "FINISHED WITH ERRORS" : "COMPLETE"));
  return nFailed ? 1 : 0;
}
