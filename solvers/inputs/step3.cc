// ============================================================
// STEP 3 - MIP signal: AvalancheMicroscopic + AvalancheGrid for the
// electrons, DriftLineRKF::DriftIon() for the ions
//
// Ion signal
//   Ions are drifted with DriftLineRKF::DriftIon(x,y,z,t,w). The weight w
//   lets one drift line stand for w ions on the same path (the induced
//   current is linear in the charge). AvalancheMC::DriftIon() is not used:
//   with ComponentUser maps there is no medium boundary to stop the ion
//   and the run ends in std::bad_alloc.
//
//   AvalancheGrid only reports totals (GetAmountOfStartingElectrons(),
//   GetAvalancheSize()), not the growth per seed. The total is therefore
//   shared over the grid seeds in proportion to their remaining gain:
//
//     w_i = exp(alphaEff * (gasEnd - y_i))
//     n_i = w_i / sum(w) * GetAvalancheSize()
//
//   Each seed's ions start 1/alphaEff below the anode, where most of the
//   avalanche charge is produced, but never below the seed itself.
// ============================================================

//
// ------------------------------------------------------------
// FIELDS (this version): explicit 3-D neBEM tables, no FastVol
//
//   drift     neBEM_drift_field_XYZ.dat                   (step 1)
//             x y z Ex Ey Ez V [active]        V/cm, V
//   weighting neBEM_weighting_<plane>_strip<k>_XYZ.dat    (step 2)
//             x y z Ewx Ewy Ewz Vw [active]    1/cm, -
//
//   The signal methods (Heed, AvalancheMicroscopic seed stage,
//   AvalancheGrid, weighted DriftLineRKF::DriftIon for the ions,
//   time binning) are unchanged. Only the field supply changed:
//
//   * The gas gap is the y range of the tables (-0.1 .. +0.1 cm),
//     not 0.317 .. 0.517.
//   * One weighting table per strip -> one sensor electrode per strip
//     ("TopStrip<k>", "BottomStrip<k>"): one simulated event gives the
//     signal on every selected strip (including cross-talk).
//   * Interpolation is active-aware: nodes flagged active = 0 (the
//     central and side spacers) are left out of the trilinear weights,
//     so gas nodes are never mixed with the spacer field.
//   * The drift field is zero inside the central spacer and outside
//     the gas footprint (electrons stop at the wall).
//   * The old code forced Ex = Ez = 0 ("uniform in x, z"). This is kept
//     as the default: AvalancheGrid is a 1-D model along y, and the
//     transverse field at the track is numerical noise (~1e-9 V/cm).
//     --keep-transverse uses the full 3-D field from the tables.
//   * The MIP crosses the gap at (x0, z0), which must be gas and NOT
//     over the central spacer. Default: x0 = 0 (centre of the centre
//     top strip), z0 = 2.25 cm.
//   * AvalancheGrid is a Cartesian grid and a zero-field node (above
//     the spacer) would be invalid. It therefore covers only a window
//     of +-GRID_HALF_WIDTH around (x0, z0) (default +-0.3 cm with 0.02 cm
//     lateral cells) and the program checks that this window is gas.
// ============================================================

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <TApplication.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TStyle.h>

#include "Garfield/AvalancheGrid.hh"
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentUser.hh"
#include "Garfield/DriftLineRKF.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"

using namespace Garfield;
#define LOG(x) std::cout << x << std::endl
using Clock = std::chrono::steady_clock;
static double elapsedSec(const Clock::time_point t0) {
  return std::chrono::duration<double>(Clock::now() - t0).count();
}

// ============================================================
// USER CONFIGURATION
// ============================================================
static const std::string GAS_FILE =
    "../gas/c2h2f4_95-5_ic4h10_4-2_sf6_0-3.gas";      // RPC_GAS_FILE overrides (patch_step3.py)
static const std::string ION_MOBILITY_FILE =
    "../gas/IonMobility_C8Hn+_iC4H10.txt";            // RPC_ION_FILE overrides (patch_step3.py)
static std::string MAP_DIR = ".";   // set by patch_step3.py / run_signals.sh
static const std::string DRIFT_MAP_NAME = "Elmer_drift_field_XYZ.dat";


// In-plane geometry: must match RPCGeom.h.
static constexpr double GAS_HALF       = 4.5;    // gas footprint half width, x and z [cm]
static constexpr double SPACER_HALF    = 0.55;   // central spacer half width [cm]
static constexpr bool   CENTRAL_SPACER = true;   // RPCGeom::useCentralSpacer
static constexpr int    N_STRIPS       = 3;      // strips per plane
static constexpr double STRIP_PITCH    = 3.0;    // [cm]
static constexpr std::size_t MAX_ELECTRODES = 18;

// The gas gap in world coordinates. Set from the drift table after loading.
static double gasStart = -0.1;
static double gasEnd   = +0.1;

static constexpr double MICRO_TIME = 5.0;
static constexpr int    GRID_Y_STEPS = 401;
// Lateral grid cell [cm]. The old 61-step grid over 10 cm had 0.167 cm cells; the neighbour strips'
// weighting-field tails fall by e in about 0.3 cm, so with that cell size the neighbour signals were
// dominated by the lateral node an electron happened to occupy (opposite sign on mirror strips).
// 0.02 cm gives stable, same-sign signals on strips 1 and 3. --grid-cell 0.1667 --grid-half 1 restores the old grid.
static double GRID_CELL_XZ = 0.02;
static double GRID_HALF_WIDTH = 0.3;                  // grid window around (x0, z0) [cm]; --grid-half (31 x 401 x 31 nodes with the default cell)
static constexpr double GRID_MAX_AVALANCHE = 1.e20;
static bool ZERO_TRANSVERSE = true;                   // old Ex = Ez = 0 behaviour; --keep-transverse switches it off
// The component area extends this far beyond the gas in y (the sensor area stays
// exactly the gas). The field functions clamp y, so the field simply continues.
// A grid/area boundary exactly on the first and last grid layer can make those
// layers invalid (strict inside-test), so the component must be a little larger.
static constexpr double AREA_MARGIN_Y = 0.020;            // [cm]
static bool GRID_FULL = false;                            // --grid-full: grid over the whole gas footprint (old layout)
static bool GRID_DEBUG = false;                           // --grid-debug: AvalancheGrid::EnableDebugging()
static bool IGNORE_GRID_TEST = false;                     // --ignore-grid-test: continue even if the self-test fails

// Gas footprint: inside the side spacers and outside the central spacer.
inline bool inGas(double x, double z) {
  if (std::abs(x) >= GAS_HALF || std::abs(z) >= GAS_HALF) return false;
  if (CENTRAL_SPACER && std::abs(x) <= SPACER_HALF && std::abs(z) <= SPACER_HALF) return false;
  return true;
}

// ============================================================
// 3-D MAP
//
// Reads x y z f1 f2 f3 f4 [active]. Regular grid, trilinear interpolation
// that skips inactive nodes (weights renormalised over the active corners).
// ============================================================
class GridMap3D {
 public:
  bool Load(const std::string& filename) {
    std::ifstream fin(filename);
    if (!fin) { std::cerr << "ERROR: Cannot open map: " << filename << "\n"; return false; }
    struct Row { double x, y, z, f[4]; int act; };
    std::vector<Row> rows;
    bool anyFlag = false;
    std::string line;
    while (std::getline(fin, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream iss(line);
      Row r{};
      if (!(iss >> r.x >> r.y >> r.z >> r.f[0] >> r.f[1] >> r.f[2] >> r.f[3])) continue;
      int a = -1;
      if (iss >> a) anyFlag = true;
      r.act = a;
      rows.push_back(r);
    }
    if (rows.empty()) { std::cerr << "ERROR: No data found in " << filename << "\n"; return false; }

    xs.clear(); ys.clear(); zs.clear();
    for (const auto& r : rows) { xs.push_back(r.x); ys.push_back(r.y); zs.push_back(r.z); }
    UniqueSort(xs); UniqueSort(ys); UniqueSort(zs);
    const size_t n = xs.size() * ys.size() * zs.size();
    if (rows.size() != n || xs.size() < 2 || ys.size() < 2 || zs.size() < 2) {
      std::cerr << "ERROR: " << filename << " is not a full regular grid ("
                << rows.size() << " rows, " << xs.size() << " x " << ys.size()
                << " x " << zs.size() << ")\n";
      return false;
    }
    values.assign(n, {{0., 0., 0., 0.}});
    active.assign(n, 0);
    for (const auto& r : rows) {
      const size_t ix = std::lower_bound(xs.begin(), xs.end(), r.x - 1.e-9) - xs.begin();
      const size_t iy = std::lower_bound(ys.begin(), ys.end(), r.y - 1.e-9) - ys.begin();
      const size_t iz = std::lower_bound(zs.begin(), zs.end(), r.z - 1.e-9) - zs.begin();
      const size_t k = Index(ix, iy, iz);
      values[k] = {{r.f[0], r.f[1], r.f[2], r.f[3]}};
      // No flag column: take the gas footprint from the geometry constants.
      const bool act = anyFlag ? (r.act == 1) : inGas(r.x, r.z);
      active[k] = (act && std::isfinite(r.f[0]) && std::isfinite(r.f[1]) &&
                   std::isfinite(r.f[2]) && std::isfinite(r.f[3])) ? 1 : 0;
    }
    size_t nAct = 0;
    for (char a : active) nAct += (a != 0);
    std::cout << "Loaded map: " << filename << " (" << rows.size() << " points, "
              << xs.size() << " x " << ys.size() << " x " << zs.size() << ", "
              << nAct << " active" << (anyFlag ? "" : "; flags from geometry") << ")\n";
    return true;
  }

  // clampY: outside the y range use the nearest y plane (end points of drift
  // lines on the boundary). x and z outside the table always fail.
  bool Interpolate(double x, double y, double z, double& f1, double& f2, double& f3,
                   double& f4, bool clampY = false) const {
    if (xs.size() < 2 || ys.size() < 2 || zs.size() < 2) return false;
    if (clampY) y = std::min(std::max(y, ys.front()), ys.back());
    if (x < xs.front() || x > xs.back() || y < ys.front() || y > ys.back() ||
        z < zs.front() || z > zs.back())
      return false;
    const size_t i0 = std::min<size_t>(std::upper_bound(xs.begin(), xs.end(), x) - xs.begin() - 1, xs.size() - 2);
    const size_t j0 = std::min<size_t>(std::upper_bound(ys.begin(), ys.end(), y) - ys.begin() - 1, ys.size() - 2);
    const size_t k0 = std::min<size_t>(std::upper_bound(zs.begin(), zs.end(), z) - zs.begin() - 1, zs.size() - 2);
    const double tx = (x - xs[i0]) / (xs[i0 + 1] - xs[i0]);
    const double ty = (y - ys[j0]) / (ys[j0 + 1] - ys[j0]);
    const double tz = (z - zs[k0]) / (zs[k0 + 1] - zs[k0]);
    double wsum = 0., acc[4] = {0., 0., 0., 0.};
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b)
        for (int c = 0; c < 2; ++c) {
          const size_t k = Index(i0 + a, j0 + b, k0 + c);
          if (!active[k]) continue;                      // skip spacer / bad nodes
          const double w = (a ? tx : 1. - tx) * (b ? ty : 1. - ty) * (c ? tz : 1. - tz);
          wsum += w;
          for (int n = 0; n < 4; ++n) acc[n] += w * values[k][n];
        }
    if (wsum < 1.e-12) return false;
    f1 = acc[0] / wsum; f2 = acc[1] / wsum; f3 = acc[2] / wsum; f4 = acc[3] / wsum;
    return true;
  }

  // Min / max of column `comp` (0..3) over the active nodes.
  bool ActiveRange(int comp, double& lo, double& hi) const {
    bool any = false;
    for (size_t k = 0; k < values.size(); ++k) {
      if (!active[k]) continue;
      const double v = values[k][comp];
      if (!any) { lo = hi = v; any = true; } else { lo = std::min(lo, v); hi = std::max(hi, v); }
    }
    return any;
  }

  double XMin() const { return xs.front(); } double XMax() const { return xs.back(); }
  double YMin() const { return ys.front(); } double YMax() const { return ys.back(); }
  double ZMin() const { return zs.front(); } double ZMax() const { return zs.back(); }

 private:
  std::vector<std::array<double, 4>> values;
  std::vector<char> active;
  std::vector<double> xs, ys, zs;
  size_t Index(size_t ix, size_t iy, size_t iz) const { return (ix * ys.size() + iy) * zs.size() + iz; }
  static void UniqueSort(std::vector<double>& v) {
    std::sort(v.begin(), v.end());
    std::vector<double> tmp;
    for (double x : v) if (tmp.empty() || std::abs(x - tmp.back()) > 1.e-9) tmp.push_back(x);
    v.swap(tmp);
  }
};

static GridMap3D driftMap;
static std::vector<GridMap3D> wMaps;     // one weighting map per electrode

void DriftField(double x, double y, double z, double& ex, double& ey, double& ez) {
  ex = ey = ez = 0.;
  if (!inGas(x, z)) return;                 // spacer or outside the gas: no drift
  double potential = 0.;
  if (!driftMap.Interpolate(x, y, z, ex, ey, ez, potential, true)) { ex = ey = ez = 0.; return; }
  if (ZERO_TRANSVERSE) { ex = 0.; ez = 0.; }
}
double DriftPotential(double x, double y, double z) {
  double ex, ey, ez, potential;
  return driftMap.Interpolate(x, y, z, ex, ey, ez, potential, true) ? potential : 0.;
}

// ------------------------------------------------------------
// Weighting fields: ComponentUser takes plain function pointers, so one
// instantiation per electrode index (the map is wMaps[K]).
// ------------------------------------------------------------
using WFFn = void (*)(const double, const double, const double, double&, double&, double&);
using WPFn = double (*)(const double, const double, const double);

template <std::size_t K>
void WFieldK(const double x, const double y, const double z, double& wx, double& wy, double& wz) {
  wx = wy = wz = 0.;
  double vw;
  if (K < wMaps.size()) wMaps[K].Interpolate(x, y, z, wx, wy, wz, vw, true);
}
template <std::size_t K>
double WPotK(const double x, const double y, const double z) {
  double wx, wy, wz, vw = 0.;
  if (K < wMaps.size() && wMaps[K].Interpolate(x, y, z, wx, wy, wz, vw, true)) return vw;
  return 0.;
}
template <std::size_t... I>
std::array<WFFn, sizeof...(I)> MakeWF(std::index_sequence<I...>) { return {{&WFieldK<I>...}}; }
template <std::size_t... I>
std::array<WPFn, sizeof...(I)> MakeWP(std::index_sequence<I...>) { return {{&WPotK<I>...}}; }

struct Electrode {
  std::string label;   // "TopStrip2"
  std::string plane;   // "top" / "bottom"
  int strip;           // 1-based
};

static double stripCentre(int strip1) { return (strip1 - 1 - 0.5 * (N_STRIPS - 1)) * STRIP_PITCH; }

int main(int argc, char** argv) {
  TApplication app("rpc_step3_hybrid", &argc, argv);
  gStyle->SetOptStat(0);

  int maxPrimaries = -1;
  double startMargin = 0.020;
  double microTime = MICRO_TIME;
  double x0 = 0.0, z0 = 2.25;
  std::string planeArg = "top", stripArg = "all";
  for (int i=1;i<argc;++i) {
    const std::string a = argv[i];
    if (a=="--max-primaries" && i+1<argc) maxPrimaries=std::atoi(argv[++i]);
    else if (a=="--start-margin" && i+1<argc) startMargin=std::atof(argv[++i]);
    else if (a=="--micro-time" && i+1<argc) microTime=std::atof(argv[++i]);
    else if (a=="--x0" && i+1<argc) x0=std::atof(argv[++i]);
    else if (a=="--z0" && i+1<argc) z0=std::atof(argv[++i]);
    else if (a=="--grid-half" && i+1<argc) GRID_HALF_WIDTH=std::atof(argv[++i]);
    else if (a=="--grid-cell" && i+1<argc) GRID_CELL_XZ=std::atof(argv[++i]);
    else if (a=="--maps" && i+1<argc) MAP_DIR=argv[++i];
    else if (a=="--plane" && i+1<argc) planeArg=argv[++i];
    else if (a=="--strip" && i+1<argc) stripArg=argv[++i];
    else if (a=="--zero-transverse") ZERO_TRANSVERSE=true;
    else if (a=="--keep-transverse") ZERO_TRANSVERSE=false;
    else if (a=="--grid-full") GRID_FULL=true;
    else if (a=="--grid-debug") GRID_DEBUG=true;
    else if (a=="--ignore-grid-test") IGNORE_GRID_TEST=true;
  }
  if (planeArg!="top" && planeArg!="bottom" && planeArg!="both") {
    std::cerr << "ERROR: --plane must be top, bottom or both\n"; return 1;
  }
  if (stripArg!="all" && (std::atoi(stripArg.c_str())<1 || std::atoi(stripArg.c_str())>N_STRIPS)) {
    std::cerr << "ERROR: --strip must be 'all' or 1.." << N_STRIPS << "\n"; return 1;
  }

  LOG("====================================================");
  LOG("RPC step 3: electrons (Micro+Grid), ions (DriftLineRKF)");
  LOG("====================================================");

  // ---- electrodes to read out ----
  std::vector<Electrode> electrodes;
  for (const std::string& plane : {std::string("top"), std::string("bottom")}) {
    if (planeArg!="both" && planeArg!=plane) continue;
    for (int k=1;k<=N_STRIPS;k++) {
      if (stripArg!="all" && std::atoi(stripArg.c_str())!=k) continue;
      electrodes.push_back({(plane=="top"?"TopStrip":"BottomStrip")+std::to_string(k), plane, k});
    }
  }
  if (electrodes.empty() || electrodes.size()>MAX_ELECTRODES) {
    std::cerr << "ERROR: " << electrodes.size() << " electrodes selected (max " << MAX_ELECTRODES << ")\n";
    return 1;
  }

  // ---- load maps ----
  const auto t0 = Clock::now();
  if (!driftMap.Load(MAP_DIR + "/" + DRIFT_MAP_NAME)) return 1;
  wMaps.assign(electrodes.size(), GridMap3D());
  for (size_t e=0;e<electrodes.size();++e) {
    const std::string f = MAP_DIR + "/Elmer_weighting_" + electrodes[e].plane +
                          "_strip" + std::to_string(electrodes[e].strip) + "_XYZ.dat";
    if (!wMaps[e].Load(f)) return 1;
    if (std::abs(wMaps[e].XMin()-driftMap.XMin())>1e-6 || std::abs(wMaps[e].XMax()-driftMap.XMax())>1e-6 ||
        std::abs(wMaps[e].YMin()-driftMap.YMin())>1e-6 || std::abs(wMaps[e].YMax()-driftMap.YMax())>1e-6 ||
        std::abs(wMaps[e].ZMin()-driftMap.ZMin())>1e-6 || std::abs(wMaps[e].ZMax()-driftMap.ZMax())>1e-6) {
      std::cerr << "ERROR: weighting map " << f << " is on a different mesh than the drift map\n";
      return 1;
    }
    double lo = 0., hi = 0.;
    if (wMaps[e].ActiveRange(3, lo, hi)) {
      LOG("  " << electrodes[e].label << ": Vw in the gas = " << lo << " .. " << hi
          << ((lo < -0.02 || hi > 1.02) ? "   <-- WARNING: outside [0,1]; this table is not a valid weighting field" : ""));
    }
  }
  LOG("[timing] map loading: " << elapsedSec(t0) << " s");
  {   // The stack is mirror symmetric: strip k and strip N+1-k of a plane must have the same Vw range.
    for (size_t a=0;a<electrodes.size();++a) for (size_t b=a+1;b<electrodes.size();++b) {
      if (electrodes[a].plane!=electrodes[b].plane || electrodes[a].strip+electrodes[b].strip!=N_STRIPS+1) continue;
      double la=0.,ha=0.,lb=0.,hb=0.;
      if (!wMaps[a].ActiveRange(3,la,ha) || !wMaps[b].ActiveRange(3,lb,hb)) continue;
      const double rel = 200.*std::abs(ha-hb)/std::max(ha+hb,1.e-30);
      LOG("  mirror check " << electrodes[a].label << " / " << electrodes[b].label
          << ": max Vw " << ha << " vs " << hb << "  (" << rel << " % apart)"
          << (rel>3. ? "   <-- WARNING: mirror-symmetric strips differ; one of these tables is numerically unreliable" : ""));
    }
  }

  // The gas gap is the y range of the tables.
  gasStart = driftMap.YMin();
  gasEnd   = driftMap.YMax();
  LOG("Gas gap from the tables: y = " << gasStart << " .. " << gasEnd << " cm = "
      << (gasEnd-gasStart)*10. << " mm");
  LOG("Microscopic seed time = "<<microTime<<" ns   Start margin = "<<startMargin<<" cm");
  if (maxPrimaries>0) LOG("DEBUG: limiting to "<<maxPrimaries<<" primaries");
  LOG((ZERO_TRANSVERSE ? "Transverse drift field: Ex = Ez = 0 forced (old behaviour; AvalancheGrid is a 1-D model along y). --keep-transverse uses the full 3-D field."
                       : "Transverse drift field: kept from the tables (--keep-transverse)."));

  // ---- track position and grid window ----
  if (!inGas(x0, z0)) {
    std::cerr << "ERROR: track position (x0,z0) = (" << x0 << "," << z0
              << ") is outside the gas or over the central spacer.\n";
    return 1;
  }
  double gw = std::min({GRID_HALF_WIDTH, GAS_HALF-std::abs(x0)-0.01, GAS_HALF-std::abs(z0)-0.01});
  if (CENTRAL_SPACER) {
    const bool overlap = (x0-gw < SPACER_HALF && x0+gw > -SPACER_HALF &&
                          z0-gw < SPACER_HALF && z0+gw > -SPACER_HALF);
    if (overlap) gw = std::min(gw, std::max(std::abs(x0), std::abs(z0)) - SPACER_HALF - 0.01);
  }
  if (gw < 0.05) {
    std::cerr << "ERROR: no room for the grid window around (" << x0 << "," << z0 << ")\n"; return 1;
  }
  if (gw < GRID_HALF_WIDTH) LOG("NOTE: grid window reduced to +-" << gw << " cm (gas edge / spacer)");
  double gxMin=x0-gw, gxMax=x0+gw, gzMin=z0-gw, gzMax=z0+gw;
  int gridXSteps = (int)std::ceil(2.*gw/GRID_CELL_XZ) + 1;
  int gridZSteps = gridXSteps;
  if (GRID_FULL) {   // old layout: one grid over the whole gas footprint, 61 steps
    gxMin=gzMin=-(GAS_HALF-0.01); gxMax=gzMax=GAS_HALF-0.01; gridXSteps=gridZSteps=61;
    LOG("NOTE: --grid-full: grid over the whole gas footprint. Nodes above the central spacer "
        "have zero field; this is only a diagnostic.");
  }
  if (GRID_CELL_XZ < 0.005) { std::cerr << "ERROR: --grid-cell must be >= 0.005 cm\n"; return 1; }
  LOG("Lateral grid cell = " << GRID_CELL_XZ << " cm (the weighting-field tails of the neighbour strips fall by e in about 0.3 cm)");
  LOG("MIP crosses the gap at x0 = " << x0 << ", z0 = " << z0 << " cm; grid x[" << gxMin << "," << gxMax
      << "] z[" << gzMin << "," << gzMax << "] (" << gridXSteps << " x " << GRID_Y_STEPS << " x " << gridZSteps << " nodes)");

  // The electrode the MIP sits over (for the main output).
  size_t primary = 0; double best = 1.e30;
  for (size_t e=0;e<electrodes.size();++e) {
    const double pos = (electrodes[e].plane=="top") ? x0 : z0;
    const double d = std::abs(pos - stripCentre(electrodes[e].strip));
    const double dpen = d + (electrodes[e].plane==electrodes.front().plane ? 0. : 1.e3);
    if (dpen < best) { best = dpen; primary = e; }
  }
  LOG("Read-out electrodes:");
  for (size_t e=0;e<electrodes.size();++e)
    LOG("  " << electrodes[e].label << (e==primary ? "   <- main (nearest to the track)" : ""));

  MediumMagboltz gas;
  if (!gas.LoadGasFile(GAS_FILE)) { std::cerr<<"ERROR: gas file\n"; return 1; }
  // Ion mobility MUST be loaded for DriftIon() to compute ion velocity.
  if (!gas.LoadIonMobility(ION_MOBILITY_FILE)) { std::cerr<<"ERROR: ion mobility\n"; return 1; }

  // ---- component: drift field + one weighting field per electrode ----
  static const auto WF = MakeWF(std::make_index_sequence<MAX_ELECTRODES>{});
  static const auto WP = MakeWP(std::make_index_sequence<MAX_ELECTRODES>{});

  ComponentUser field;
  field.SetElectricField(DriftField);
  field.SetPotential(DriftPotential);
  for (size_t e=0;e<electrodes.size();++e) {
    field.SetWeightingField(WF[e], electrodes[e].label);
    field.SetWeightingPotential(WP[e], electrodes[e].label);
  }
  field.SetArea(-GAS_HALF, gasStart-AREA_MARGIN_Y, -GAS_HALF, GAS_HALF, gasEnd+AREA_MARGIN_Y, GAS_HALF);
  field.SetMedium(&gas);

  const double yMid = 0.5*(gasStart+gasEnd);
  double ex0,ey0,ez0,driftPotential0;
  if (!driftMap.Interpolate(x0,yMid,z0,ex0,ey0,ez0,driftPotential0,true)) {
    std::cerr << "ERROR: no drift field at the track position\n"; return 1;
  }
  if (ey0 >= 0.)
    LOG("WARNING: Ey >= 0 at the track: electrons would drift toward gasStart, but this code "
        "assumes the anode at gasEnd (top graphite = +HV gives Ey < 0).");
  LOG("Transverse field at the track: |Ex|=" << std::abs(ex0) << "  |Ez|=" << std::abs(ez0)
      << " V/cm  (" << 100.*std::hypot(ex0,ez0)/std::max(std::abs(ey0),1.e-30) << " % of |Ey|)");

  double vx,vy,vz,alpha,eta,dl,dtDiff;
  gas.ElectronVelocity(0.,ey0,0.,0.,0.,0.,vx,vy,vz);
  gas.ElectronTownsend(0.,ey0,0.,0.,0.,0.,alpha);
  gas.ElectronAttachment(0.,ey0,0.,0.,0.,0.,eta);
  gas.ElectronDiffusion(0.,ey0,0.,0.,0.,0.,dl,dtDiff);
  double ivx,ivy,ivz;
  gas.IonVelocity(0.,ey0,0.,0.,0.,0.,ivx,ivy,ivz);
  const double vDrift = std::abs(vy);
  const double vIon   = std::abs(ivy);
  const double alphaEff = alpha-eta;
  const double tTransit = (gasEnd-gasStart)/vDrift;

  LOG("\n=== GAS TRANSPORT ===");
  LOG("Ey="<<ey0<<" V/cm  v_e=("<<vx<<","<<vy<<","<<vz<<") cm/ns  |vy|="<<vDrift*1e4<<" um/ns");
  LOG("v_ion="<<vIon*1e4<<" um/ns");
  LOG("alpha="<<alpha<<" eta="<<eta<<" alphaEff="<<alphaEff<<" /cm  tTransit="<<tTransit<<" ns");

  const int nBins = 2500;
  const double tMax = std::max(4.*tTransit, 4.*microTime);
  const double tStep = tMax/nBins;
  std::vector<double> timeAxis(nBins);
  for (int i=0;i<nBins;++i) timeAxis[i]=i*tStep;

  Sensor sensor;
  sensor.AddComponent(&field);
  for (const auto& el : electrodes) sensor.AddElectrode(&field, el.label);
  sensor.SetTimeWindow(0., tStep, nBins);
  sensor.SetArea(-GAS_HALF, gasStart, -GAS_HALF,
                  GAS_HALF, gasEnd,    GAS_HALF);

  // ---- weighting potential check, every electrode ----
  LOG("\n=== SENSOR WEIGHTING POTENTIAL TEST ===");
  bool wpOK = true;
  for (size_t e=0;e<electrodes.size();++e) {
    for (double y : {gasStart+0.010, yMid, gasEnd-0.010}) {
      const double wp = sensor.WeightingPotential(x0,y,z0, electrodes[e].label);
      const double wpMap = WP[e](x0,y,z0);
      LOG(electrodes[e].label<<"  y="<<y<<"  map W="<<wpMap<<"  sensor W="<<wp);
      if (!std::isfinite(wp) || std::abs(wp-wpMap)>1e-6) wpOK=false;
    }
  }
  if (!wpOK) { std::cerr<<"ERROR: sensor weighting potential mismatch.\n"; return 1; }
  // Neighbour strips: the induced signal is proportional to the CHANGE of W along the electron path
  // and to Ew. Print both at the track so the size and sign of the cross-talk can be checked
  // against the tables (mirror strips must give identical numbers at x0 = 0).
  LOG("\nWeighting field at the track (x0,z0), per electrode:  dW = W(anode side) - W(cathode side)");
  for (size_t e=0;e<electrodes.size();++e) {
    double wx,wy,wz; WF[e](x0,yMid,z0,wx,wy,wz);
    const double dW = WP[e](x0,gasEnd-0.001,z0) - WP[e](x0,gasStart+0.001,z0);
    LOG("  " << electrodes[e].label << ":  dW = " << dW << "   Ew=(" << wx << "," << wy << "," << wz << ") 1/cm at mid-gap");
  }
  LOG("SUCCESS: sensor weighting potentials connected correctly for all " << electrodes.size() << " electrodes.");

  // ---- electrons: AvalancheMicroscopic (seed) + AvalancheGrid ----
  AvalancheMicroscopic avmc;
  avmc.SetSensor(&sensor);
  avmc.UseWeightingPotential();
  avmc.EnableSignalCalculation();

  AvalancheGrid avgrid;
  avgrid.SetSensor(&sensor);
  avgrid.SetGrid(gxMin, gxMax, gridXSteps,
                 gasStart, gasEnd, GRID_Y_STEPS,
                 gzMin, gzMax, gridZSteps);
  avgrid.SetElectronTownsend(alpha);
  avgrid.SetElectronAttachment(eta);
  avgrid.SetMaxAvalancheSize(GRID_MAX_AVALANCHE);
  if (GRID_DEBUG) avgrid.EnableDebugging();

  // ---- sensor field at the grid nodes (needs status 0 and a medium) ----
  {
    LOG("\n=== SENSOR FIELD AT GRID NODES ===");
    const double pts[4][3] = {{x0,yMid,z0},{x0,gasStart,z0},{x0,gasEnd,z0},{gxMin,gasStart+0.01,gzMin}};
    for (const auto& q : pts) {
      double ex,ey,ez; Medium* med=nullptr; int st=-99;
      sensor.ElectricField(q[0],q[1],q[2],ex,ey,ez,med,st);
      LOG("  (" << q[0] << "," << q[1] << "," << q[2] << "): E=(" << ex << "," << ey << "," << ez
          << ")  status=" << st << "  medium=" << (med ? "yes" : "NONE"));
    }
  }

  // ---- grid self-test: one electron 100 um from the cathode must grow to roughly
  // exp(alphaEff * distance). If the grid gives 0, no seed will ever be accepted
  // and the whole signal would silently be missing.
  {
    const double yT = gasStart + 0.010;
    avgrid.Reset();
    avgrid.AddElectron(x0, yT, z0, 0., 1);
    avgrid.StartGridAvalanche();
    const long long nT = avgrid.GetAvalancheSize();
    const double expect = std::exp(alphaEff*(gasEnd-yT));
    LOG("\n=== GRID SELF-TEST ===");
    LOG("1 electron at y=" << yT << " -> initial=" << avgrid.GetAmountOfStartingElectrons()
        << "  final=" << nT << "   (rough expectation exp(alphaEff*d) = " << expect << ")");
    avgrid.Reset();
    if (nT <= 0) {
      LOG("GRID SELF-TEST FAILED: AvalancheGrid accepts no electron in this configuration.");
      LOG("  Try:  --grid-full   (old layout)   and   --grid-debug   (AvalancheGrid messages).");
      if (!IGNORE_GRID_TEST) return 2;
    }
  }

  // ---- ions: separate DriftLineRKF on the same sensor; only DriftIon()
  // is called, the electrons are handled above.
  DriftLineRKF driftIon;
  driftIon.SetSensor(&sensor);
  driftIon.UseWeightingPotential();
  driftIon.SetMaximumStepSize(0.005);   // 50 um cap

  TrackHeed track(&sensor);
  track.SetParticle("pion");
  track.SetMomentum(7.e9);
  track.CrossInactiveMedia(true);

  LOG("\n=== RUNNING EVENT ===");
  sensor.ClearSignal();
  avgrid.Reset();

  const auto tHeed = Clock::now();
  track.NewTrack(x0, gasStart+startMargin, z0, 0., 0., 1., 0.);

  struct Primary { double x,y,z,t,e,dx,dy,dz; };
  std::vector<Primary> primaries;
  int nClusters=0, nRejected=0;
  for (const auto& cluster : track.GetClusters()) {
    if (cluster.y<gasStart || cluster.y>gasEnd) { ++nRejected; continue; }
    ++nClusters;
    for (const auto& e : cluster.electrons) {
      if (e.y<gasStart || e.y>gasEnd || !inGas(e.x, e.z)) continue;
      primaries.push_back({e.x,e.y,e.z,e.t, e.e, e.dx,e.dy,e.dz});
    }
  }
  LOG("[timing] HEED="<<elapsedSec(tHeed)<<" s  clusters="<<nClusters
      <<"  rejected="<<nRejected<<"  primaries="<<primaries.size());

  if (!primaries.empty()) {
    double yMinP=primaries[0].y, yMaxP=primaries[0].y, ySum=0.;
    for (const auto& p : primaries) {
      yMinP=std::min(yMinP,p.y); yMaxP=std::max(yMaxP,p.y); ySum+=p.y;
    }
    LOG("Cluster y-range: ["<<yMinP<<", "<<yMaxP<<"]  mean="<<ySum/primaries.size()
        <<"  (expect this to span close to the full ["<<gasStart<<", "<<gasEnd<<"] gap)");
  }

  if (primaries.empty()) { std::cerr<<"ERROR: no primaries in gas.\n"; return 1; }
  if (maxPrimaries>0 && (int)primaries.size()>maxPrimaries) {
    LOG("DEBUG: truncating to "<<maxPrimaries);
    primaries.resize(maxPrimaries);
  }

  // ============================================================
  // MICROSCOPIC SEED STAGE
  // ============================================================
  const auto tHybrid = Clock::now();
  int nMicroCalls=0, nMicroFailed=0;
  long long nEndpoints=0;
  std::map<int,int> statusHist;

  struct GridSeedElectron { double x,y,z,t; };
  std::vector<GridSeedElectron> gridSeeds;
  gridSeeds.reserve(primaries.size()*2);

  for (const auto& p : primaries) {
    avmc.SetTimeWindow(p.t, p.t+microTime);
    ++nMicroCalls;
    const bool ok = avmc.AvalancheElectron(p.x, p.y, p.z, p.t, 0.1);
    if (!ok) { ++nMicroFailed; continue; }

    for (const auto& e : avmc.GetElectrons()) {
      ++nEndpoints;
      statusHist[e.status]++;
      if (e.status != -17) continue;
      if (e.path.empty()) continue;
      const auto& p2 = e.path.back();
      // Seeds must lie inside the grid window (this also keeps them out of the spacer).
      if (p2.x<gxMin||p2.x>gxMax||p2.y<gasStart||p2.y>gasEnd||p2.z<gzMin||p2.z>gzMax) continue;
      gridSeeds.push_back({p2.x,p2.y,p2.z,p2.t});
    }
  }

  LOG("\n=== MICROSCOPIC SEED STAGE ===");
  LOG("calls="<<nMicroCalls<<"  failed="<<nMicroFailed<<"  endpoints="<<nEndpoints);
  LOG("Status code histogram:");
  for (const auto& kv : statusHist) LOG("  status="<<kv.first<<"  count="<<kv.second);
  LOG("Valid grid seed electrons (status=-17) = "<<gridSeeds.size());

  // ============================================================
  // MICRO -> GRID HANDOFF (electrons)
  // ============================================================
  avgrid.Reset();
  int nGridAccepted=0;
  for (const auto& e : gridSeeds) {
    avgrid.AddElectron(e.x,e.y,e.z,e.t,1);
    ++nGridAccepted;
  }
  LOG("\n=== MICRO -> GRID HANDOFF ===");
  LOG("Grid AddElectron calls = "<<nGridAccepted);

  avgrid.StartGridAvalanche();
  const long long gridFinalSize = avgrid.GetAvalancheSize();
  LOG("\n=== GRID AVALANCHE (electrons) ===");
  LOG("Grid initial electrons = "<<avgrid.GetAmountOfStartingElectrons());
  LOG("Grid final avalanche electrons = "<<gridFinalSize);
  LOG("[timing] electron hybrid total = "<<elapsedSec(tHybrid)<<" s");
  if (gridFinalSize<=0 && !gridSeeds.empty())
    LOG("WARNING: AvalancheGrid returned no electrons for " << gridSeeds.size()
        << " seeds. The signal below contains only the microscopic stage and is NOT valid.");

  // ============================================================
  // ions: DriftLineRKF::DriftIon(), weighted per grid seed
  // ============================================================
  const auto tIon = Clock::now();

  // weight per seed from its distance to the anode (gasEnd; Ey < 0,
  // so electrons drift towards +y)
  std::vector<double> rawWeight(gridSeeds.size());
  double rawWeightSum = 0.;
  for (size_t i=0;i<gridSeeds.size();++i) {
    const double distToAnode = std::max(0., gasEnd - gridSeeds[i].y);
    rawWeight[i] = std::exp(alphaEff * distToAnode);
    rawWeightSum += rawWeight[i];
  }

  // scale so that the ion counts add up to the AvalancheGrid total
  int nIonCalls=0, nIonFail=0;
  double totalIonWeightAssigned=0.;
  for (size_t i=0;i<gridSeeds.size();++i) {
    if (rawWeightSum<=0.) break;
    const double n_i = rawWeight[i]/rawWeightSum * (double)gridFinalSize;
    if (n_i < 1.0) continue;   // skip negligible contributors

    const auto& s = gridSeeds[i];
    // ions start 1/alphaEff below the anode, but not below the seed
    const double yIonBirth = std::max(s.y, gasEnd - 1.0/std::max(alphaEff,1.0));
    const double tIonBirth = s.t + std::max(0., yIonBirth - s.y)/vDrift;

    const size_t w = (size_t)std::llround(n_i);
    ++nIonCalls;
    if (!driftIon.DriftIon(s.x, yIonBirth, s.z, tIonBirth, w)) { ++nIonFail; continue; }
    totalIonWeightAssigned += (double)w;
  }

  LOG("\n=== ION SIGNAL (DriftLineRKF::DriftIon, weighted per grid seed) ===");
  LOG("DriftIon calls = "<<nIonCalls<<"  failed = "<<nIonFail);
  LOG("Total ion weight assigned = "<<totalIonWeightAssigned
      <<"  (target: grid final electron count = "<<gridFinalSize<<")");
  LOG("[timing] ion drift total = "<<elapsedSec(tIon)<<" s");

  // ============================================================
  // SIGNAL EXTRACTION -- electron, ion, total, every electrode
  // ============================================================
  struct Sig { std::vector<double> e, ion, tot; };
  std::vector<Sig> sig(electrodes.size());
  for (size_t k=0;k<electrodes.size();++k) {
    sig[k].e.assign(nBins,0.); sig[k].ion.assign(nBins,0.); sig[k].tot.assign(nBins,0.);
    for (int i=0;i<nBins;++i) {
      sig[k].e[i]   = sensor.GetElectronSignal(electrodes[k].label,i);
      sig[k].ion[i] = sensor.GetIonSignal(electrodes[k].label,i);
      sig[k].tot[i] = sensor.GetSignal(electrodes[k].label,i);
    }
  }

  // Signed peak (largest |I|) and integrated charge. The sign depends on the
  // electrode: for the top strips the weighting field points the same way as
  // the drift field, for the bottom strips against it.
  struct Peak { double v=0., t=0.; };
  auto peakOf = [&](const std::vector<double>& s) {
    Peak p;
    for (int i=0;i<nBins-1;++i) if (std::abs(s[i])>std::abs(p.v)) { p.v=s[i]; p.t=timeAxis[i]; }
    return p;
  };
  auto chargeOf = [&](const std::vector<double>& s) {
    double q=0.;
    for (int i=0;i<nBins-1;++i) q+=0.5*(s[i]+s[i+1])*tStep;
    return q;
  };

  LOG("\n====================================================");
  LOG("FINAL MIP SIGNAL SUMMARY (electron + ion, native)");
  LOG("====================================================");
  const double qMain = chargeOf(sig[primary].tot);
  double expectRatio = 0.;
  { double wx_,wy_,wz_; WF[primary](x0,yMid,z0,wx_,wy_,wz_); expectRatio = std::abs(wy_)/alphaEff; }
  for (size_t k=0;k<electrodes.size();++k) {
    const Peak pe=peakOf(sig[k].e), pi=peakOf(sig[k].ion), pt=peakOf(sig[k].tot);
    const double qE=chargeOf(sig[k].e), qI=chargeOf(sig[k].ion), qT=chargeOf(sig[k].tot);
    double maxDiff=0.;
    for (int i=0;i<nBins;++i)
      maxDiff=std::max(maxDiff,std::abs(sig[k].tot[i]-(sig[k].e[i]+sig[k].ion[i])));
    LOG("\n--- "<<electrodes[k].label<<(k==primary?"  (main)":"")<<" ---");
    LOG("Peak electron="<<pe.v<<" fC/ns @"<<pe.t<<" ns   Q_e="<<qE<<" fC");
    LOG("Peak ion="<<pi.v<<" fC/ns @"<<pi.t<<" ns   Q_ion="<<qI<<" fC");
    LOG("Peak total="<<pt.v<<" fC/ns @"<<pt.t<<" ns   Q_total="<<qT<<" fC"
        <<((k==primary || std::abs(qMain)<=0.) ? std::string()
           : "   ("+std::to_string(100.*qT/qMain)+" % of the main strip)"));
    const double qAval = (double)gridFinalSize * 1.602177e-4;     // grid avalanche charge [fC]
    if (qAval > 0.)
      LOG("Q_e / (N_e e) = " << qE/qAval << "   Q_ion / Q_e = " << (qE!=0. ? qI/qE : 0.)
          << (k==primary ? "   (expect about |Ew,y|/alphaEff = " + std::to_string(expectRatio) + ")" : std::string()));
    LOG("Consistency check |Total-(E+I)|_max = "<<maxDiff<<" (should be ~0)");
  }
  LOG("[timing] TOTAL runtime = "<<elapsedSec(t0)<<" s");

  auto writeSignal = [&](const std::string& name, const Sig& s, const std::string& label) {
    std::ofstream f(name);
    f<<"# time_ns I_total_fC_ns I_electron_fC_ns I_ion_fC_ns   electrode "<<label<<"\n";
    for (int i=0;i<nBins;++i)
      f<<std::setprecision(12)<<timeAxis[i]<<" "<<s.tot[i]<<" "<<s.e[i]<<" "<<s.ion[i]<<"\n";
  };
  writeSignal("mip_signal_hybrid_ions.dat", sig[primary], electrodes[primary].label);   // central strip
  for (size_t k=0;k<electrodes.size();++k)
    writeSignal("mip_signal_hybrid_ions_" + electrodes[k].label + ".dat", sig[k], electrodes[k].label);

  const Sig& m = sig[primary];
  TCanvas* c = new TCanvas("cSignal","Hybrid MIP signal + ions",1600,500);
  c->Divide(3,1);
  c->cd(1);
  TGraph* gT = new TGraph(nBins, timeAxis.data(), m.tot.data());
  gT->SetTitle(Form("Total signal, %s;time [ns];I [fC/ns]", electrodes[primary].label.c_str()));
  gT->SetLineWidth(2);
  gT->Draw("AL"); gPad->SetGrid();
  c->cd(2);
  TGraph* gE = new TGraph(nBins, timeAxis.data(), m.e.data());
  gE->SetTitle("Electron signal;time [ns];I_{e} [fC/ns]");
  gE->SetLineColor(kBlue+1); gE->SetLineWidth(2);
  gE->Draw("AL"); gPad->SetGrid();
  c->cd(3);
  TGraph* gI = new TGraph(nBins, timeAxis.data(), m.ion.data());
  gI->SetTitle("Ion signal;time [ns];I_{ion} [fC/ns]");
  gI->SetLineColor(kRed+1); gI->SetLineWidth(2);
  gI->Draw("AL"); gPad->SetGrid();
  c->SaveAs("mip_signal_hybrid_ions.pdf");

  if (electrodes.size()>1) {
    static const int colours[] = {kBlack, kBlue+1, kRed+1, kGreen+2, kMagenta+1, kOrange+7,
                                  kCyan+2, kViolet+1, kGray+2, kTeal+3, kPink+7, kAzure+7,
                                  kSpring+4, kYellow+2, kBlue-7, kRed-7, kGreen-6, kMagenta-6};
    TCanvas* cAll = new TCanvas("cAll","Signals on all electrodes",1200,700);
    TLegend* legAll = new TLegend(0.65,0.55,0.88,0.88);
    for (size_t k=0;k<electrodes.size();++k) {
      TGraph* g = new TGraph(nBins, timeAxis.data(), sig[k].tot.data());
      g->SetTitle("Total signal on every electrode;time [ns];I [fC/ns]");
      g->SetLineColor(colours[k%18]); g->SetLineWidth(k==primary?3:2);
      g->Draw(k==0 ? "AL" : "L SAME");
      legAll->AddEntry(g, electrodes[k].label.c_str(), "l");
    }
    legAll->Draw(); gPad->SetGrid();
    cAll->SaveAs("mip_signal_hybrid_ions_all.pdf");
  }

  LOG("\nOutput: mip_signal_hybrid_ions.pdf, mip_signal_hybrid_ions.dat (main strip),"
      " mip_signal_hybrid_ions_<electrode>.dat");
  LOG("Usage: ./step3_hybrid_ions --max-primaries 20 --micro-time 5.0 [--plane top|bottom|both]"
      " [--strip all|k] [--x0 0] [--z0 2.25] [--grid-half 0.3] [--grid-cell 0.02] [--keep-transverse] [--grid-full] [--grid-debug] [--maps DIR]");
  LOG("Done.");
  app.Run(true);
  return 0;
}
