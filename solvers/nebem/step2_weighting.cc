// ============================================================
// STEP 2: WEIGHTING-FIELD TABLES FOR ALL STRIPS (neBEM)
//
// The strip count, width and gap come from the RPCGeom.hh next to this file
// (written per layout by nebem/run_case.sh and nebem/run_v2.sh), so the program
// is compiled once per layout. The gas file is optional (RPC_GAS_FILE or the
// path in RPCGrid.hh): only eps = 1 of the gas matters here.
//
// For each strip a separate neBEM problem is solved in which
//
//   strip k            = 1 V   (Ramo convention)
//   every other strip  = 0 V   (both planes)
//   graphite           = DIELECTRIC (transparent to fast signals)
//
// With the electrodes at 1 V / 0 V the "electric field" that neBEM
// returns IS the weighting field: Ew in V/cm per volt = 1/cm, and the
// "potential" is the dimensionless weighting potential.
//
// Output, one file per strip, on the SAME mesh as the drift map:
//
//   neBEM_weighting_<plane>_strip<k>_XYZ.dat   (k = 1..nStrips)
//   columns: x y z Ewx Ewy Ewz Vw active        (cm, 1/cm, -)
//
// Usage:
//   ./step2_weighting                 all top strips
//   ./step2_weighting bottom          all bottom strips
//   ./step2_weighting both            top, then bottom
//   ./step2_weighting top 2           only top strip 2
//
// Environment:
//   RPC_ELEM=<cm>     neBEM target element size (default 1.0)
//   RPC_NMIN, RPC_NMAX  limits on the number of elements along one edge of a
//                     primitive (both must be set). A small RPC_ELEM then
//                     refines thin features (strips, mylar) while the large
//                     faces stop at RPC_NMAX elements per edge.
//   RPC_THREADS=<n>   threads for neBEM (default 1)
//
// Each strip is solved in its own forked process, so every solve starts
// from a clean state and its memory is returned to the OS afterwards.
//
// Loading (check the exact signature in your Garfield++ version; the
// weighting loader may not take the trailing "active" column, in which
// case set kWriteActiveColumn = false below):
//   cmp.LoadWeightingField(file, "XYZ", true /*potential*/);
// with its own readout label for each strip.
// ============================================================

#include <sys/wait.h>
#include <unistd.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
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

// Set false if your LoadWeightingField() does not accept a flag column.
constexpr bool kWriteActiveColumn = true;

// Probe point used for the per-strip summary and the symmetry check:
// RPCGrid::probeAlong from the centre along the strip (clear of the central spacer).
constexpr double kProbeAlong = RPCGrid::probeAlong;

static std::string planeName(const bool top) { return top ? "top" : "bottom"; }

static std::string stemOf(const bool top, const int strip0) {
  return planeName(top) + "_strip" + std::to_string(strip0 + 1);
}

// ------------------------------------------------------------
// Solve ONE strip and write its table. Returns 0 on success.
// ------------------------------------------------------------
static int solveOneStrip(const bool top, const int strip0) {
  using namespace RPCGrid;

  const std::string stem = stemOf(top, strip0);
  LOG("\n============================================================");
  LOG(" WEIGHTING FIELD: " << stem << "  (1 V on this strip)");
  LOG("============================================================");

  // ---- media ----
  // The gas file is loaded only so the gas medium is set up exactly as in
  // step 1 (only its dielectric constant matters here).
  // The gas only enters through its dielectric constant (1), so a missing
  // gas file is not an error. RPC_GAS_FILE overrides the path in RPCGrid.hh.
  MediumMagboltz gas;
  {
    const char* g = std::getenv("RPC_GAS_FILE");
    const std::string gf = g ? g : gasFile();
    if (std::ifstream(gf).good()) gas.LoadGasFile(gf);
    else LOG("  NOTE: gas file " << gf << " not found; using the default gas medium (eps = 1).");
  }

  Medium glass;     glass.SetDielectricConstant(epsGlass);
  Medium mylar;     mylar.SetDielectricConstant(epsMylar);
  Medium honeycomb; honeycomb.SetDielectricConstant(epsHoney);
  Medium spacer;    spacer.SetDielectricConstant(epsSpacer);
  Medium graphiteDielectric;
  graphiteDielectric.SetDielectricConstant(epsGraphiteWt);
  MediumConductor copper;

  std::vector<SolidBox*> boxes;
  int rc = 0;

  {
    GeometrySimple geo;
    LayerY L;

    buildWeightingGeometry(geo, gas, glass, honeycomb, mylar, spacer,
                           graphiteDielectric, copper, L, boxes,
                           strip0, top);

    LOG("  Solids: " << boxes.size()
        << "   gas = " << L.gasStart << " to " << L.gasEnd << " cm");

    if (std::abs(L.gasStart + 0.100) > 1.e-10 ||
        std::abs(L.gasEnd   - 0.100) > 1.e-10) {
      std::fprintf(stderr, "ERROR: gas gap is not centred at y = 0.\n");
      rc = 1;
    }

    if (rc == 0) {
      const double elem = envDouble("RPC_ELEM", 1.0);
      const int threads = std::max(1, (int)envDouble("RPC_THREADS", 1));
      const int nmin    = (int)envDouble("RPC_NMIN", -1);
      const int nmax    = (int)envDouble("RPC_NMAX", -1);
      LOG("  neBEM solve, target element size = " << elem << " cm, threads = " << threads);
      if (nmin > 0 && nmax >= nmin)
        LOG("  elements per primitive edge limited to [" << nmin << ", " << nmax << "]");

      ComponentNeBem3d nebem;
      nebem.SetGeometry(&geo);
      nebem.SetTargetElementSize(elem);
      nebem.SetNumberOfThreads(threads);
      if (nmin > 0 && nmax >= nmin) nebem.SetMinMaxNumberOfElements(nmin, nmax);
      nebem.SetFastVolOptions(0, 0, 0);
      nebem.SetStoreInvMatrix(0);
      nebem.SetReadInvMatrix(0);
      nebem.SetWtFldFastVolOptions(0, 0, 0, 0);

      if (!nebem.Initialise()) {
        LOG("ERROR: neBEM initialisation failed for " << stem);
        rc = 1;
      } else {
        auto getW = [&](double x, double y, double z,
                        double& wx, double& wy, double& wz,
                        double& vw, int& status) {
          Medium* m = nullptr;
          nebem.ElectricField(x, y, z, wx, wy, wz, vw, m, status);
        };

        const std::string file =
            "neBEM_weighting_" + stem + "_XYZ.dat";
        std::ofstream out(file);
        if (!out.is_open()) {
          LOG("ERROR: could not create " << file);
          rc = 1;
        } else {
          out << "# neBEM weighting field, " << stem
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
          LOG("  Active gas nodes = " << nActive << ", non-finite = " << nBad);
          LOG("  Vw range in gas  = " << vMin << " to " << vMax
              << "   (must lie within [0, 1])");
          if (vMin < -0.02 || vMax > 1.02)
            LOG("  WARNING: weighting potential outside [0,1] by more than "
                "2 % -- the mesh is too coarse for this solve.");

          // ---- probe above the centre of this strip, mid-gap ----
          const double px = top ? stripCenter(strip0) : kProbeAlong;
          const double pz = top ? kProbeAlong : stripCenter(strip0);
          double wx = 0., wy = 0., wz = 0., vw = 0.;
          int status = 0;
          getW(px, 0.0, pz, wx, wy, wz, vw, status);

          std::ofstream sum("wt_probe_" + stem + ".txt");
          sum << std::setprecision(12) << vw << " " << wx << " "
              << wy << " " << wz << " " << status << "\n";
          LOG("  Probe (" << px << ", 0, " << pz << "): Vw = " << vw
              << "  Ew = (" << wx << ", " << wy << ", " << wz << ") 1/cm");
        }
      }
    }
  }  // nebem and geo are destroyed here, before the solids are deleted

  for (auto* b : boxes) delete b;
  return rc;
}

// ------------------------------------------------------------
// Read back the probe values and compare mirror-image strips.
// ------------------------------------------------------------
static void summarise(const bool top) {
  LOG("\n------------------------------------------------------------");
  LOG(" SUMMARY (" << planeName(top) << " plane): Vw at mid-gap above each strip");
  LOG("------------------------------------------------------------");

  std::vector<double> vw(nStrips, std::nan(""));
  for (int i = 0; i < nStrips; ++i) {
    std::ifstream in("wt_probe_" + stemOf(top, i) + ".txt");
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
    LOG("  WARNING: the geometry is mirror-symmetric, so differences above a "
        "few % indicate a mesh problem. Refine with RPC_ELEM.");
}

// ------------------------------------------------------------
// MAIN
// ------------------------------------------------------------
int main(int argc, char** argv) {

  const std::string planeArg = (argc > 1) ? argv[1] : "top";
  const std::string stripArg = (argc > 2) ? argv[2] : "all";

  std::vector<bool> planes;
  if (planeArg == "top")         planes = {true};
  else if (planeArg == "bottom") planes = {false};
  else if (planeArg == "both")   planes = {true, false};
  else {
    std::cerr << "usage: " << argv[0]
              << " [top|bottom|both] [strip 1.." << nStrips << "|all]\n";
    return 2;
  }

  // Single strip: solve in this process.
  if (stripArg != "all") {
    const int k = std::atoi(stripArg.c_str());
    if (k < 1 || k > nStrips || planes.size() != 1) {
      std::cerr << "a single strip needs plane = top or bottom and "
                   "strip in 1.." << nStrips << "\n";
      return 2;
    }
    return solveOneStrip(planes[0], k - 1);
  }

  // All strips: one child process per solve.
  int nFailed = 0;
  for (const bool top : planes) {
    for (int i = 0; i < nStrips; ++i) {
      std::cout << std::flush;
      std::fflush(nullptr);

      const pid_t pid = fork();
      if (pid < 0) {
        std::perror("fork");
        return 1;
      }
      if (pid == 0) {
        const int rc = solveOneStrip(top, i);
        std::cout << std::flush;
        std::fflush(nullptr);
        _exit(rc);
      }

      int status = 0;
      waitpid(pid, &status, 0);
      if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        LOG("ERROR: " << stemOf(top, i) << " failed.");
        ++nFailed;
      }
    }
    summarise(top);
  }

  LOG("\nSTEP 2 WEIGHTING FIELDS " << (nFailed ? "FINISHED WITH ERRORS" : "COMPLETE"));
  return nFailed ? 1 : 0;
}
