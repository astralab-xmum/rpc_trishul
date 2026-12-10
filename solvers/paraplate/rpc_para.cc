// ============================================================
// rpc_para.cc -- ComponentParallelPlate drift + weighting field maps
//
// Same RPC as the Elmer and neBEM runs: geometry constants come from RPCGeom.hh and the maps are
// written on the RPCGrid mesh in the same XYZ text format as step1_drift / step2_weighting:
//     x y z Fx Fy Fz V active            (cm, V/cm or 1/cm, V or -)
// Coordinates are the neBEM/Elmer ones: gas gap centred at y = 0, x/z in-plane, 10 x 10 cm.
//
// Output (prefix "ParaPlate", override with RPC_PREFIX):
//   ParaPlate_drift_field_XYZ.dat
//   ParaPlate_weighting_top_plane_XYZ.dat / ..._bottom_plane_XYZ.dat   (full read-out planes)
//   ParaPlate_weighting_<top|bottom>_strip<k>_XYZ.dat                  (AddStrip electrodes, see below)
//
// Notes on ComponentParallelPlate:
//  * DRIFT model: ComponentParallelPlate applies the HV across the WHOLE stack, so mylar between the
//    graphite and the copper would take a share of it (-2.2 % in Ey). In the real detector the HV is
//    on the graphite, so for the drift field the mylar layers get eps = 1e6 (no voltage drop) and the
//    field becomes -HV/(dGas + 2 dGlass/eps_glass), as in Elmer/neBEM. The WEIGHTING models use the
//    true permittivities (copper strips sit outside the mylar).
//  * The potential reference of the component differs from Elmer/neBEM (top = +HV, bottom = 0): the
//    program measures V at mid-gap and adds a constant so that it equals HV/2.
//  * The native WeightingField() returned 0 for plane electrodes while WeightingPotential() was right,
//    so every weighting map is built from WeightingPotential() and Ew = -grad(Vw) is taken by finite
//    differences on the grid (central, true node coordinates). Native WeightingField is only printed
//    for comparison.
//  * Native AddPixel weighting potentials are unusable here (measured: 1x1 cm pixel ~10-20 s per call, 2.8x9 cm
//    does not return). AddStrip is fast (~10 ms), so the strips are built with AddStrip(z, lz, label, fromAnode):
//    a strip along x centred at z = c with width stripWidth, INFINITE in x. Its potential depends on (z, y) only.
//      - bottom strips (along x at z = c):  Vw(x,y,z) = S(z, y)          evaluated directly,
//      - top strips (along z at x = c):     Vw(x,y,z) = S(x, y)          (same stack, x and z exchanged).
//    So each strip map needs only nz*ny (= 2121) evaluations. Differences to the Elmer/neBEM strips: the strips
//    here are infinitely long (no end fringing; matters only for |along-strip coordinate| > ~3.5 cm), the
//    opposite plane is a continuous grounded plane instead of three 0 V strips, and there are no spacers.
//
// NOT represented by a parallel-plate model (compare only the bulk, |x|,|z| < ~4 cm, away from the
// central spacer): side/central spacers, finite-size edge fringing, honeycomb.
//
// Build (paraplate/run_case.sh does this per layout):
//   g++ -O2 -std=c++17 rpc_para.cc -o rpc_para -I$GARFIELD_INSTALL/include $(root-config --cflags --libs) -L$GARFIELD_INSTALL/lib -lGarfield -Wl,-rpath,$GARFIELD_INSTALL/lib
// Run:  ./rpc_para [--no-strips]      env: RPC_PREFIX, RPC_CALL_TIMEOUT (s, default 60)
// ============================================================
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include <signal.h>
#include <sys/wait.h>
#include <unistd.h>

#include "Garfield/ComponentParallelPlate.hh"
#include "Garfield/GeometrySimple.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/SolidBox.hh"

#include "RPCGrid.hh"

#define LOG(x) std::cout << x << std::endl

using namespace Garfield;
using Clock = std::chrono::steady_clock;
using Vec = std::vector<double>;

// 1-based layers: 1 Cu | 2 Mylar | 3 Graphite | 4 Glass | 5 GAS | 6 Glass | 7 Graphite | 8 Mylar | 9 Cu
static const int kGasLayer = 5;
static const std::string kBottom = "BottomCopper";
static const std::string kTop = "TopCopper";

static std::string envStr(const char* n, const char* def) {
  const char* s = std::getenv(n);
  return s ? s : def;
}

struct Stack {
  std::vector<double> eps, thick;
  std::vector<int> sigmaIndex;
  double total = 0.;
};

// drift = true : mylar made "transparent" (eps = 1e6) so that the HV acts between the graphite layers
static Stack makeStack(const bool drift) {
  using namespace RPCGeom;
  using namespace RPCGrid;
  Stack s;
  const double epCopper = 1.e6;
  // drift: HV acts between the graphite layers (mylar and graphite behave as conductors, eps = 1e6)
  // weighting: graphite is TRANSPARENT (eps = epsGraphiteWt = 1, as in Elmer/neBEM), mylar has its true eps
  const double epGraphite = drift ? 1.e6 : epsGraphiteWt;
  const double epMyl = drift ? 1.e6 : epsMylar;
  s.eps = {epCopper, epMyl, epGraphite, epsGlass, 1.0, epsGlass, epGraphite, epMyl, epCopper};
  s.thick = {dCopper, dMylar, dGraphite, dGlass, dGas, dGlass, dGraphite, dMylar, dCopper};
  s.sigmaIndex = {3, 7};
  for (double t : s.thick) s.total += t;
  return s;
}

struct Model {
  std::unique_ptr<SolidBox> box;
  std::unique_ptr<GeometrySimple> geo;
  std::unique_ptr<ComponentParallelPlate> cmp;
  double yShift = 0.;  // y_stack = y_map + yShift
};

static void build(Model& m, const Stack& s, Medium* gas, const double hv, const bool strips, const bool topFlag = true) {
  using namespace RPCGeom;
  m.cmp.reset(new ComponentParallelPlate());
  m.cmp->Setup(s.eps.size(), s.eps, s.thick, hv, s.sigmaIndex);
  if (!strips) {
    m.cmp->AddPlane(kBottom, !topFlag);
    m.cmp->AddPlane(kTop, topFlag);
  } else {
    // AddStrip(z, lz, label, fromAnode): strip along x centred at z with width lz; fromAnode selects the plane
    for (int k = 0; k < nStrips; ++k) {
      const double c = stripCenter(k);
      m.cmp->AddStrip(c, stripWidth, "TopStrip" + std::to_string(k + 1), topFlag);
      m.cmp->AddStrip(c, stripWidth, "BottomStrip" + std::to_string(k + 1), !topFlag);
    }
  }
  m.box.reset(new SolidBox(0., s.total / 2., 0., detectorX / 2., s.total / 2., detectorZ / 2.));
  m.geo.reset(new GeometrySimple());
  m.geo->AddSolid(m.box.get(), gas);
  m.cmp->SetGeometry(m.geo.get());
  m.cmp->SetMedium(gas);
  double g0 = 0., g1 = 0.;
  m.cmp->getZBoundFromLayer(kGasLayer, g0, g1);
  m.yShift = 0.5 * (g0 + g1);
}

// Run f() in a child process; give up after timeoutSec. Returns false on timeout/failure.
static bool timedCall(const std::function<double()>& f, const double timeoutSec, double& result, double& seconds) {
  int fd[2];
  if (pipe(fd) != 0) return false;
  std::cout << std::flush;
  const auto t0 = Clock::now();
  const pid_t pid = fork();
  if (pid < 0) return false;
  if (pid == 0) {
    close(fd[0]);
    const double r = f();
    (void)!write(fd[1], &r, sizeof(r));
    _exit(0);
  }
  close(fd[1]);
  int status = 0;
  bool done = false;
  while (std::chrono::duration<double>(Clock::now() - t0).count() < timeoutSec) {
    if (waitpid(pid, &status, WNOHANG) == pid) { done = true; break; }
    usleep(20000);
  }
  seconds = std::chrono::duration<double>(Clock::now() - t0).count();
  if (!done) { kill(pid, SIGKILL); waitpid(pid, &status, 0); close(fd[0]); return false; }
  const bool ok = WIFEXITED(status) && read(fd[0], &result, sizeof(result)) == (ssize_t)sizeof(result);
  close(fd[0]);
  return ok;
}

int main(int argc, char** argv) {
  using namespace RPCGrid;
  using namespace RPCGeom;
  static_assert(nx == nz && nx % 2 == 1, "grid must be square with a node at 0");
  bool doStrips = true;
  for (int i = 1; i < argc; ++i)
    if (!std::strcmp(argv[i], "--no-strips")) doStrips = false;
  const std::string prefix = envStr("RPC_PREFIX", "ParaPlate");

  LOG("============================================================");
  LOG(" ComponentParallelPlate field maps (RPC " << detectorX << " x " << detectorZ << " cm^2)");
  LOG("============================================================");
  MediumMagboltz gas;
  gas.LoadGasFile(gasFile());

  // ---------- coordinates of the grid (map coordinates, y sampled 1 um inside the gas) ----------
  const size_t NT = (size_t)nx * ny * nz;
  Vec xv(nx), yv(ny), zv(nz);
  for (unsigned i = 0; i < nx; ++i) xv[i] = node(xmin, xmax, nx, i);
  for (unsigned i = 0; i < ny; ++i) yv[i] = yEval(node(ymin, ymax, ny, i));
  for (unsigned i = 0; i < nz; ++i) zv[i] = node(zmin, zmax, nz, i);
  auto id = [&](unsigned ix, unsigned iy, unsigned iz) { return ((size_t)ix * ny + iy) * nz + iz; };

  // ---------- generic writer ----------
  auto writeFile = [&](const std::string& fn, const std::string& what, const std::string& cols,
                       const std::function<std::array<double, 4>(unsigned, unsigned, unsigned)>& f) {
    std::ofstream out(fn);
    if (!out.is_open()) { LOG("ERROR: cannot create " << fn); std::exit(1); }
    out << "# ComponentParallelPlate " << what << "\n# Format: XYZ\n# Columns: " << cols << "\n";
    out << "# XMIN = " << std::setprecision(12) << xmin << ", XMAX = " << xmax << ", NX = " << nx << "\n";
    out << "# YMIN = " << ymin << ", YMAX = " << ymax << ", NY = " << ny << "\n";
    out << "# ZMIN = " << zmin << ", ZMAX = " << zmax << ", NZ = " << nz << "\n";
    out << "# Parallel-plate model: no spacers, infinite plates; 'active' uses the same footprint flag as the other maps.\n";
    out << std::scientific << std::setprecision(12);
    unsigned long long nAct = 0, nBad = 0;
    for (unsigned ix = 0; ix < nx; ++ix)
      for (unsigned iy = 0; iy < ny; ++iy)
        for (unsigned iz = 0; iz < nz; ++iz) {
          std::array<double, 4> a = f(ix, iy, iz);
          std::array<double, 3> g{0., 0., 0.};
          (void)g;
          bool active = inGasFootprint(xv[ix], zv[iz]);
          if (!std::isfinite(a[0]) || !std::isfinite(a[1]) || !std::isfinite(a[2]) || !std::isfinite(a[3])) {
            a = {0., 0., 0., 0.}; active = false; ++nBad;
          }
          if (active) ++nAct;
          out << xv[ix] << " " << node(ymin, ymax, ny, iy) << " " << zv[iz] << " "
              << a[0] << " " << a[1] << " " << a[2] << " " << a[3] << " " << (active ? 1 : 0) << "\n";
        }
    LOG("wrote " << fn << "   active " << nAct << "  non-finite " << nBad);
  };

  // ======================= DRIFT MODEL =======================
  const Stack stackD = makeStack(true), stackW = makeStack(false);
  LOG("Stack total thickness = " << stackW.total << " cm   (Cu, Mylar, Graphite, Glass, GAS, Glass, Graphite, Mylar, Cu)");
  Model D, P, S;
  double hv = HV;
  build(D, stackD, &gas, hv, false);
  auto getE = [&](double x, double y, double z, double& ex, double& ey, double& ez, double& v, int& st) {
    Component* c = D.cmp.get();
    Medium* med = nullptr;
    c->ElectricField(x, y + D.yShift, z, ex, ey, ez, v, med, st);
  };
  double ex, ey, ez, v0; int st;
  getE(0., 0., 0., ex, ey, ez, v0, st);
  LOG("\nProbe at gas mid-point with +HV: Ey = " << ey << " V/cm, V = " << v0 << ", status " << st);
  if (ey > 0.) {
    LOG("Polarity opposite to Elmer/neBEM (top = +HV): rebuilding with -HV.");
    hv = -HV;
    build(D, stackD, &gas, hv, false);
    getE(0., 0., 0., ex, ey, ez, v0, st);
  }
  const double vOffset = 0.5 * HV - v0;   // component's potential reference differs from Elmer/neBEM
  const double expEy = -HV / (dGas + 2. * dGlass / epsGlass);
  LOG("[drift] Ey(mid-gap) = " << ey << " V/cm   expected " << expEy << "   (" << 100. * std::abs(ey - expEy) / std::abs(expEy)
      << " % apart);  potential offset added to V: " << vOffset << " V (V(mid-gap) -> " << v0 + vOffset << ")");

  writeFile(prefix + "_drift_field_XYZ.dat", "drift electric field (mylar transparent, HV on graphite)",
            "x[cm] y[cm] z[cm] Ex[V/cm] Ey[V/cm] Ez[V/cm] V[V] active[0/1]",
            [&](unsigned ix, unsigned iy, unsigned iz) {
              double a, b, c, v; int s;
              getE(xv[ix], yv[iy], zv[iz], a, b, c, v, s);
              return std::array<double, 4>{a, b, c, v + vOffset};
            });

  // ======================= WEIGHTING: helpers =======================
  auto gradient = [&](const Vec& W, Vec& gx, Vec& gy, Vec& gz) {      // Ew = -grad(Vw) on the grid
    gx.assign(NT, 0.); gy.assign(NT, 0.); gz.assign(NT, 0.);
    for (unsigned ix = 0; ix < nx; ++ix)
      for (unsigned iy = 0; iy < ny; ++iy)
        for (unsigned iz = 0; iz < nz; ++iz) {
          const unsigned x0 = ix ? ix - 1 : 0, x1 = ix + 1 < nx ? ix + 1 : nx - 1;
          const unsigned y0 = iy ? iy - 1 : 0, y1 = iy + 1 < ny ? iy + 1 : ny - 1;
          const unsigned z0 = iz ? iz - 1 : 0, z1 = iz + 1 < nz ? iz + 1 : nz - 1;
          gx[id(ix, iy, iz)] = -(W[id(x1, iy, iz)] - W[id(x0, iy, iz)]) / (xv[x1] - xv[x0]);
          gy[id(ix, iy, iz)] = -(W[id(ix, y1, iz)] - W[id(ix, y0, iz)]) / (yv[y1] - yv[y0]);
          gz[id(ix, iy, iz)] = -(W[id(ix, iy, z1)] - W[id(ix, iy, z0)]) / (zv[z1] - zv[z0]);
        }
  };
  auto writeWeighting = [&](const std::string& tag, const std::string& label, const Vec& W) {
    Vec gx, gy, gz;
    gradient(W, gx, gy, gz);
    writeFile(prefix + "_weighting_" + tag + "_XYZ.dat",
              "weighting field, " + label + " = 1 V, everything else 0 V (Ew = -grad Vw on the grid)",
              "x[cm] y[cm] z[cm] Ewx[1/cm] Ewy[1/cm] Ewz[1/cm] Vw[-] active[0/1]",
              [&](unsigned ix, unsigned iy, unsigned iz) {
                const size_t k = id(ix, iy, iz);
                return std::array<double, 4>{gx[k], gy[k], gz[k], W[k]};
              });
  };

  // ======================= PLANE WEIGHTING =======================
  bool topFlag = true;                 // value of 'fromAnode' that puts an electrode at the TOP (large y)
  build(P, stackW, &gas, hv, false, topFlag);
  {
    Component* c = P.cmp.get();
    const double d = 1.e-5;
    auto dVdy = [&]() {
      return (c->WeightingPotential(0., P.yShift + d, 0., kTop) - c->WeightingPotential(0., P.yShift - d, 0., kTop)) / (2. * d);
    };
    if (dVdy() < 0.) {   // TopCopper = 1 V must have Vw rising towards the top
      topFlag = false;
      LOG("\nNOTE: AddPlane(..., fromAnode = true) is the electrode at the BOTTOM (y = 0) in this Garfield version; swapping the flags.");
      build(P, stackW, &gas, hv, false, topFlag);
      c = P.cmp.get();
    }
    double wx = 0, wy = 0, wz = 0;
    c->WeightingField(0., P.yShift, 0., wx, wy, wz, kTop);
    const double fd = -(c->WeightingPotential(0., P.yShift + d, 0., kTop) - c->WeightingPotential(0., P.yShift - d, 0., kTop)) / (2. * d);
    const double sTransp = dGas + 2. * dGlass / epsGlass + 2. * dMylar / epsMylar + 2. * dGraphite;
    LOG("\n[weight] TopCopper = 1 V, mid-gap: Vw = " << c->WeightingPotential(0., P.yShift, 0., kTop)
        << "   native Ew,y = " << wy << "   -dVw/dy = " << fd << "   estimate (transparent graphite) " << -1. / sTransp << " 1/cm");
    LOG("         (Elmer top strip 2 centre: Ew,y = -3.373 1/cm, Vw = 0.499)");
  }
  for (int top = 1; top >= 0; --top) {
    Component* c = P.cmp.get();
    const std::string label = top ? kTop : kBottom;
    Vec W(NT);
    for (unsigned ix = 0; ix < nx; ++ix)
      for (unsigned iy = 0; iy < ny; ++iy)
        for (unsigned iz = 0; iz < nz; ++iz) W[id(ix, iy, iz)] = c->WeightingPotential(xv[ix], yv[iy] + P.yShift, zv[iz], label);
    writeWeighting(top ? "top_plane" : "bottom_plane", label, W);
  }

  if (!doStrips) { LOG("\n--no-strips: done."); return 0; }

  // ======================= STRIP WEIGHTING (AddStrip) =======================
  build(S, stackW, &gas, hv, true, topFlag);
  Component* cs = S.cmp.get();
  const double callTimeout = std::atof(envStr("RPC_CALL_TIMEOUT", "60").c_str());
  LOG("\n[strips] TopStrip2 weighting potential at mid-gap vs transverse distance from the strip centre"
      " (each call has a " << callTimeout << " s watchdog); Elmer reference in brackets:");
  {
    const double dist[5] = {0., 1.0, 1.4, 2.0, 3.0};
    const double ref[5] = {0.499, 0.41, 0.31, 0.08, 0.0};
    bool ok = true;
    for (int i = 0; i < 5; ++i) {
      double w = 0., dt = 0.;
      const double zq = dist[i];
      if (!timedCall([&]() { return cs->WeightingPotential(0., S.yShift, zq, "TopStrip2"); }, callTimeout, w, dt)) {
        LOG("   TIMEOUT: strip evaluation did not return; strip maps skipped (drift and plane maps are written).");
        return 0;
      }
      LOG("   d = " << dist[i] << " cm   Vw = " << w << "   [" << ref[i] << "]   (" << dt << " s)");
      if (std::abs(w - ref[i]) > 0.06) ok = false;
    }
    if (!ok) LOG("   WARNING: profile differs from Elmer by more than 0.06 -- check that lz of AddStrip is the FULL width.");
  }

  // 2-D tables: Sbot[k][iz][iy] = potential of strip k of the "bottom-labelled" electrode vs (z, y); Stop[k][ix][iy] likewise.
  // (the strip is infinite along x, so x is irrelevant: evaluate at x = 0)
  const auto t0 = Clock::now();
  std::vector<Vec> Sb(nStrips, Vec((size_t)nz * ny)), St(nStrips, Vec((size_t)nx * ny));
  for (int k = 0; k < nStrips; ++k)
    for (unsigned i = 0; i < nz; ++i)
      for (unsigned iy = 0; iy < ny; ++iy) {
        Sb[k][(size_t)i * ny + iy] = cs->WeightingPotential(0., yv[iy] + S.yShift, zv[i], "BottomStrip" + std::to_string(k + 1));
        St[k][(size_t)i * ny + iy] = cs->WeightingPotential(0., yv[iy] + S.yShift, xv[i], "TopStrip" + std::to_string(k + 1));
      }
  LOG("evaluated " << 2 * nStrips * nz * ny << " strip potentials in " << std::chrono::duration<double>(Clock::now() - t0).count() << " s");

  for (int k = 0; k < nStrips; ++k) {
    Vec Wt(NT), Wb(NT);
    for (unsigned ix = 0; ix < nx; ++ix)
      for (unsigned iy = 0; iy < ny; ++iy)
        for (unsigned iz = 0; iz < nz; ++iz) {
          Wt[id(ix, iy, iz)] = St[k][(size_t)ix * ny + iy];   // top strip: along z at x = c  -> depends on (x, y)
          Wb[id(ix, iy, iz)] = Sb[k][(size_t)iz * ny + iy];   // bottom strip: along x at z = c -> depends on (z, y)
        }
    writeWeighting("top_strip" + std::to_string(k + 1), "TopStrip" + std::to_string(k + 1), Wt);
    writeWeighting("bottom_strip" + std::to_string(k + 1), "BottomStrip" + std::to_string(k + 1), Wb);
  }

  LOG("\nDone. Compare with Elmer/neBEM, e.g.\n"
      "  python3 compare_maps.py Elmer_drift_field_XYZ.dat " << prefix << "_drift_field_XYZ.dat\n"
      "  python3 compare_plane_vs_strip.py Elmer_weighting_top_strip2_XYZ.dat " << prefix << "_weighting_top_plane_XYZ.dat top 2\n"
      "  python3 compare_maps.py Elmer_weighting_top_strip2_XYZ.dat " << prefix << "_weighting_top_strip2_XYZ.dat   (look at the bulk rows; ends/spacer differ)");
  return 0;
}
