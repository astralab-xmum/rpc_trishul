// ============================================================
// RPCGrid.hh  --  shared by step1_drift.cc and step2_weighting.cc
//
// ONE definition of the field-map mesh, so the drift map and every
// weighting map are on the identical grid (ComponentGrid uses a single
// mesh for the electric and the weighting fields).
// ============================================================
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdlib>

#include "RPCGeom.hh"

namespace RPCGrid {

// ---- mesh: 10 x 10 cm footprint, gas-gap thickness in y ----
constexpr unsigned int nx = 101;
constexpr unsigned int ny = 21;
constexpr unsigned int nz = 101;

constexpr double xmin = -0.5 * RPCGeom::detectorX;
constexpr double xmax = +0.5 * RPCGeom::detectorX;
constexpr double ymin = -0.5 * RPCGeom::dGas;
constexpr double ymax = +0.5 * RPCGeom::dGas;
constexpr double zmin = -0.5 * RPCGeom::detectorZ;
constexpr double zmax = +0.5 * RPCGeom::detectorZ;

inline double node(const double lo, const double hi,
                   const unsigned int n, const unsigned int i) {
  return lo + (hi - lo) * i / double(n - 1);
}

// Nodes at y = +-0.1 cm lie exactly on the gas/glass interface, where the
// solver may return the glass-side field (smaller by eps_glass). Sample
// 1 um inside the gas instead; the stored node coordinate is unchanged.
constexpr double yEdgeEps = 1.e-4;  // cm
inline double yEval(const double y) {
  return std::min(std::max(y, ymin + yEdgeEps), ymax - yEdgeEps);
}

// Geometric "active" flag: node lies in gas, i.e. inside the 9 x 9 cm
// gas footprint and outside the 11 x 11 mm central spacer.
inline bool inGasFootprint(const double x, const double z) {
  if (std::abs(x) >= 0.5 * RPCGeom::gasSpanX) return false;
  if (std::abs(z) >= 0.5 * RPCGeom::gasSpanZ) return false;
  if (RPCGeom::useCentralSpacer &&
      std::abs(x) <= RPCGeom::buttonHalfFootprint &&
      std::abs(z) <= RPCGeom::buttonHalfFootprint) return false;
  return true;
}

// Probe distance from the centre, along a strip (cm). 5 cm on the large
// device; on a small one it is limited to half the gas half-width so the
// probe stays inside the gas and clear of the central spacer.
constexpr double probeAlong =
    (5.0 < 0.5 * (0.5 * RPCGeom::gasSpanX)) ? 5.0 : 0.5 * (0.5 * RPCGeom::gasSpanX);
static_assert(probeAlong > RPCGeom::buttonHalfFootprint + 0.5,
              "Probe point would sit on the central spacer; set it by hand.");

// ---- material constants shared by both steps ----
constexpr double epsGlass    = 7.0;
constexpr double epsMylar    = 3.1;
constexpr double epsHoney    = 1.05;
constexpr double epsSpacer   = 3.0;
// Weighting solve only: the 20 um resistive graphite is transparent to
// fast signals, so it is modelled as a dielectric. At 20 um its exact
// permittivity changes the field by well under 1 %.
constexpr double epsGraphiteWt = 1.0;

// Gas table and ion mobility: solvers/gas/ by default; override with RPC_GAS_FILE / RPC_ION_FILE.
inline const char* gasFile() {
  if (const char* e = std::getenv("RPC_GAS_FILE")) return e;
  return "../gas/c2h2f4_95-5_ic4h10_4-2_sf6_0-3.gas";
}
inline const char* ionFile() {
  if (const char* e = std::getenv("RPC_ION_FILE")) return e;
  return "../gas/IonMobility_C8Hn+_iC4H10.txt";
}

// Read a double from the environment (e.g. RPC_ELEM=0.5).
inline double envDouble(const char* name, const double def) {
  const char* s = std::getenv(name);
  return s ? std::atof(s) : def;
}

}  // namespace RPCGrid
