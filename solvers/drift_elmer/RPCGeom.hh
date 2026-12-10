#pragma once

#include "Garfield/GeometrySimple.hh"
#include "Garfield/MediumConductor.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/SolidBox.hh"

#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

namespace RPCGeom {

// ============================================================
// IN-PLANE DETECTOR GEOMETRY
// ============================================================

// Small prototype: 10 x 10 cm outer size, 3 strips per plane.
// (The earlier full-size device was 33 x 33 cm with 9 strips.)
constexpr double detectorX = 10.0;  // cm
constexpr double detectorZ = 10.0;  // cm

// Strips (same count, width and pitch on both planes), 0-based index.
//   TOP    strips run along z, are spaced along x. The centre strip is at x = 0.
//   BOTTOM strips run along x, are spaced along z. The centre strip is at z = 0.
// The two planes are therefore orthogonal.
// With 3 strips the indices 0, 1, 2 are strips 1, 2, 3 and sit at -3, 0, +3 cm.
constexpr int nStrips     = 3;
constexpr int centreStrip = (nStrips - 1) / 2;   // = 1 (strip 2)
static_assert(nStrips % 2 == 1, "An odd strip count is needed for a centred strip.");

constexpr double stripWidth = 2.8;  // cm
constexpr double stripGap   = 0.2;  // cm
constexpr double stripPitch = stripWidth + stripGap; // 3.0 cm

constexpr double activeSpan =
    nStrips * stripWidth + (nStrips - 1) * stripGap;   // 8.8 cm

// ============================================================
// MATERIAL THICKNESSES
// ============================================================

constexpr double dCopper     = 0.005;  // 50 um
constexpr double dMylar      = 0.010;  // 100 um
constexpr double dGraphite   = 0.002;  // 20 um
constexpr double dGlass      = 0.300;  // 3 mm
constexpr double dGas        = 0.200;  // 2 mm
constexpr double dHoneycomb  = 0.500;  // 5 mm

// ============================================================
// GAS SPACERS
// ============================================================

constexpr double dSideSpacer     = dGas;   // fills the 2 mm gas gap
constexpr double sideSpacerWidth = 0.500;  // 5 mm in-plane width

constexpr double buttonWidth  = 1.100;   // cm (11 mm square)
constexpr double buttonHeight = dGas;    // cm
constexpr double buttonHalfFootprint = 0.5 * buttonWidth; // 0.55 cm

constexpr double gasSpanX = detectorX - 2.0 * sideSpacerWidth; // 9.0 cm
constexpr double gasSpanZ = detectorZ - 2.0 * sideSpacerWidth; // 9.0 cm

constexpr double graphiteSpanX = gasSpanX;
constexpr double graphiteSpanZ = gasSpanZ;

// Mylar sheets have the graphite footprint; strips run the full mylar length.
constexpr double mylarSpanX  = graphiteSpanX;   // 9 cm
constexpr double mylarSpanZ  = graphiteSpanZ;   // 9 cm
constexpr double stripLength = mylarSpanZ;      // 9 cm (top: along z, bottom: along x)

// Consistency checks for the in-plane dimensions.
static_assert(detectorX == detectorZ, "The detector must be square (top and bottom strips share stripLength).");
static_assert(activeSpan <= mylarSpanX + 1.e-9,
              "The strip array is wider than the mylar/graphite footprint.");
static_assert(gasSpanX > 2.0 * buttonHalfFootprint,
              "The gas footprint is too small for the central spacer.");
static_assert(stripLength <= mylarSpanZ + 1.e-9, "Strips would overhang the mylar.");

// Central spacer on/off. Gas and both glass layers follow this flag.
constexpr bool useCentralSpacer = true;

// The graphite electrodes (conductors at fixed potential) screen the gas
// gap from everything outside them. The drift field in the gas therefore
// does NOT depend on the strips, mylar or honeycomb. Including them only
// adds 100-um-thick, ~1 MV/cm regions to the BEM problem, whose
// discretisation error leaks into the gas field. Keep this false for the
// drift solve; the pickup planes are always built for the weighting solve.
constexpr bool pickupInDriftSolve = false;

// ---- Weighting solve only: leave out layers that cost elements but add
// nothing electrostatically (the drift solve is not affected). ----
//
// Graphite: modelled as a dielectric of eps = 1 (transparent to fast
// signals), which is electrically identical to empty space. The two
// 20 um layers only add four gas-footprint-sized faces (about 15 % of all
// elements). Dropping them also removes the 20 um slit between glass and
// mylar, a nearly singular pair of panels. The stack becomes 0.004 cm
// thinner out of about 0.296 cm, so Ew,y under a strip rises by about
// 1.4 %; that is the usual "transparent electrode" model.
constexpr bool weightingIncludeGraphite  = true;
// Honeycomb (eps = 1.05) lies outside the strips, where the weighting
// field is small. Its two detector-sized slabs are about 17 % of the elements
// and should change the field under the strip by well under 1 % (not
// tested; set true to compare).
constexpr bool weightingIncludeHoneycomb = true;

// ============================================================
// HIGH VOLTAGE
// ============================================================
// TOP graphite = +HV (anode side), BOTTOM graphite = 0 V.
constexpr double HV = 12000.0; // V

// ============================================================
// Y POSITIONS OF THE RPC STACK (gas-gap centre at world y = 0)
//
// Bottom to top:
//   honeycomb | copper strips | mylar | graphite | glass | GAS |
//   glass | graphite | mylar | copper strips | honeycomb
// ============================================================

struct LayerY {
  double yHoneyBotLo=0., yHoneyBotHi=0.;
  double yCopBotLo=0.,   yCopBotHi=0.;
  double yMylBotLo=0.,   yMylBotHi=0.;
  double yGraBotLo=0.,   yGraBotHi=0.;
  double yGlsBotLo=0.,   yGlsBotHi=0.;
  double yGasLo=0.,      yGasHi=0.;
  double yGlsTopLo=0.,   yGlsTopHi=0.;
  double yGraTopLo=0.,   yGraTopHi=0.;
  double yMylTopLo=0.,   yMylTopHi=0.;
  double yCopTopLo=0.,   yCopTopHi=0.;
  double yHoneyTopLo=0., yHoneyTopHi=0.;

  double gasStart=0., gasEnd=0.;
  double totalThickness=0.;
  double yShift=0.;
};

inline LayerY computeLayerY(const bool withGraphite = true)
{
  LayerY L{};
  double y = 0.;
  const double dGra = withGraphite ? dGraphite : 0.0;

  L.yHoneyBotLo=y; y+=dHoneycomb; L.yHoneyBotHi=y;
  L.yCopBotLo  =y; y+=dCopper;    L.yCopBotHi  =y;
  L.yMylBotLo  =y; y+=dMylar;     L.yMylBotHi  =y;
  L.yGraBotLo  =y; y+=dGra;       L.yGraBotHi  =y;
  L.yGlsBotLo  =y; y+=dGlass;     L.yGlsBotHi  =y;
  L.yGasLo     =y; y+=dGas;       L.yGasHi     =y;
  L.yGlsTopLo  =y; y+=dGlass;     L.yGlsTopHi  =y;
  L.yGraTopLo  =y; y+=dGra;       L.yGraTopHi  =y;
  L.yMylTopLo  =y; y+=dMylar;     L.yMylTopHi  =y;
  L.yCopTopLo  =y; y+=dCopper;    L.yCopTopHi  =y;
  L.yHoneyTopLo=y; y+=dHoneycomb; L.yHoneyTopHi=y;

  L.totalThickness = y;               // 18.34 mm

  // Shift so the GAS-GAP CENTRE is at world y = 0.
  L.yShift = -0.5 * (L.yGasLo + L.yGasHi);

  L.gasStart = L.yGasLo + L.yShift;   // -0.1 cm
  L.gasEnd   = L.yGasHi + L.yShift;   // +0.1 cm
  return L;
}

inline double centredY(const double y, const LayerY& L) { return y + L.yShift; }

// ============================================================
// HELPERS
// ============================================================

// neBEM treats EVERY labelled solid as a weighting-field electrode. In the
// multi-electrode solve only the strips may carry labels, so this switch lets
// the builder suppress the labels on all other solids (tiles, mylar, ...).
inline bool& labelSolids() { static bool on = true; return on; }

inline Garfield::SolidBox* makeBox(
    Garfield::GeometrySimple& geo,
    std::vector<Garfield::SolidBox*>& keepAlive,
    double x, double y, double z,
    double hx, double hy, double hz,
    Garfield::Medium* medium,
    const char* label = nullptr,
    bool dielectric = false,
    bool setPotential = false,
    double potential = 0.)
{
  auto* b = new Garfield::SolidBox(x, y, z, hx, hy, hz);
  if (dielectric)   b->SetBoundaryDielectric();
  if (setPotential) b->SetBoundaryPotential(potential);
  if (label && labelSolids()) b->SetLabel(label);
  geo.AddSolid(b, medium);
  keepAlive.push_back(b);
  return b;
}

// Position of strip i (0-based) along its pitch axis (x for top strips,
// z for bottom strips). The centre strip (index centreStrip) is at 0.
inline double stripCenter(const int i)
{
  if (i < 0 || i >= nStrips)
    throw std::out_of_range("stripCenter: strip index out of range.");
  return (i - centreStrip) * stripPitch;
}

// ============================================================
// SHARED 9-PANEL TILING OF THE detectorX x detectorZ FOOTPRINT
// (4 side spacers + 4 inner panels + 1 central square)
// Used for the gas layer and both glass layers so every interface is a
// one-to-one match of equal faces.
// ============================================================

inline void addTiledLayer(
    Garfield::GeometrySimple& geo,
    std::vector<Garfield::SolidBox*>& boxes,
    const double yc, const double hy,
    Garfield::Medium* mInner,
    Garfield::Medium* mSide,
    Garfield::Medium* mCentre,
    const std::string& prefix)
{
  const double ho = 0.5 * detectorX;
  const double oz = 0.5 * detectorZ;
  const double gx = 0.5 * gasSpanX;
  const double gz = 0.5 * gasSpanZ;
  const double w  = sideSpacerWidth;
  const double a  = buttonHalfFootprint;

  auto lab = [&](const char* s) { return prefix + "_" + s; };

  makeBox(geo, boxes, -0.5 * (ho + gx), yc, 0.0,
          0.5 * w, hy, oz, mSide, lab("SideLeft").c_str(), true);
  makeBox(geo, boxes, +0.5 * (ho + gx), yc, 0.0,
          0.5 * w, hy, oz, mSide, lab("SideRight").c_str(), true);
  makeBox(geo, boxes, 0.0, yc, -0.5 * (oz + gz),
          gx, hy, 0.5 * w, mSide, lab("SideFront").c_str(), true);
  makeBox(geo, boxes, 0.0, yc, +0.5 * (oz + gz),
          gx, hy, 0.5 * w, mSide, lab("SideBack").c_str(), true);

  const double zc = 0.5 * (gz + a);
  const double zh = 0.5 * (gz - a);
  makeBox(geo, boxes, 0.0, yc, +zc, gx, hy, zh, mInner, lab("Back").c_str(),  true);
  makeBox(geo, boxes, 0.0, yc, -zc, gx, hy, zh, mInner, lab("Front").c_str(), true);

  if (useCentralSpacer) {
    const double xc = 0.5 * (gx + a);
    const double xh = 0.5 * (gx - a);
    makeBox(geo, boxes, -xc, yc, 0.0, xh, hy, a, mInner, lab("Left").c_str(),  true);
    makeBox(geo, boxes, +xc, yc, 0.0, xh, hy, a, mInner, lab("Right").c_str(), true);
    makeBox(geo, boxes, 0.0, yc, 0.0, a, hy, a, mCentre, lab("Central").c_str(), true);
  } else {
    makeBox(geo, boxes, 0.0, yc, 0.0, gx, hy, a, mInner, lab("Middle").c_str(), true);
  }
}

// ============================================================
// ONE PICKUP PLANE (top or bottom)
//
//   mylar     : ONE CONTINUOUS sheet, built as contiguous tiles, i.e.
//               a tile under each strip PLUS tiles filling the gaps and
//               margins. The sheet has no air holes, and the face under
//               each copper strip is the same size as that strip.
//   copper    : nStrips strips. Top: along z, spaced along x.
//               Bottom: along x, spaced along z (orthogonal to top).
//   honeycomb : full-size dielectric slab on the outside.
//
//   readoutStrip : strip index held at 1 V (weighting solve),
//                  or -1 for none (all strips 0 V).
// ============================================================

inline void addPickupPlane(
    Garfield::GeometrySimple& geo,
    Garfield::MediumConductor& copper,
    Garfield::Medium& honeycomb,
    Garfield::Medium& mylar,
    const LayerY& L,
    std::vector<Garfield::SolidBox*>& boxes,
    const bool top,
    const int readoutStrip,
    const bool withHoneycomb = true,
    const bool labelStrips = false)   // label the strips as weighting electrodes
{
  const char* name = top ? "Top" : "Bottom";
  const double yMyl = centredY(top ? 0.5*(L.yMylTopLo+L.yMylTopHi)
                                   : 0.5*(L.yMylBotLo+L.yMylBotHi), L);
  const double yCu  = centredY(top ? 0.5*(L.yCopTopLo+L.yCopTopHi)
                                   : 0.5*(L.yCopBotLo+L.yCopBotHi), L);
  const double yHc  = centredY(top ? 0.5*(L.yHoneyTopLo+L.yHoneyTopHi)
                                   : 0.5*(L.yHoneyBotLo+L.yHoneyBotHi), L);

  // Half extent of the mylar along the pitch axis (x for top, z for bottom).
  const double H = 0.5 * (top ? mylarSpanX : mylarSpanZ);
  int nTile = 0;

  // One mylar tile spanning [a,b] along the pitch axis.
  auto mylarTile = [&](const double a, const double b) {
    if (b - a < 1.e-9) return;
    const double u = 0.5 * (a + b), hu = 0.5 * (b - a);
    const std::string lbl = std::string(name) + "Mylar" + std::to_string(nTile++);
    if (top)
      makeBox(geo, boxes, u, yMyl, 0.0,
              hu, 0.5*dMylar, 0.5*mylarSpanZ, &mylar, lbl.c_str(), true);
    else
      makeBox(geo, boxes, 0.0, yMyl, u,
              0.5*mylarSpanX, 0.5*dMylar, hu, &mylar, lbl.c_str(), true);
  };

  // Contiguous tiling: margin | strip | gap | strip | ... | strip | margin.
  double edge = -H;
  for (int i = 0; i < nStrips; ++i) {
    const double lo = stripCenter(i) - 0.5 * stripWidth;
    const double hi = stripCenter(i) + 0.5 * stripWidth;
    mylarTile(edge, lo);   // margin (i = 0) or gap between strips
    mylarTile(lo, hi);     // tile directly under strip i
    edge = hi;
  }
  mylarTile(edge, H);      // far margin

  // Copper strips.
  for (int i = 0; i < nStrips; ++i) {
    const double v = (i == readoutStrip) ? 1.0 : 0.0;
    const std::string lbl = std::string(name) + "Strip" + std::to_string(i+1);
    Garfield::SolidBox* sb = top
        ? makeBox(geo, boxes, stripCenter(i), yCu, 0.0,
                  0.5*stripWidth, 0.5*dCopper, 0.5*stripLength,
                  &copper, lbl.c_str(), false, true, v)
        : makeBox(geo, boxes, 0.0, yCu, stripCenter(i),
                  0.5*stripLength, 0.5*dCopper, 0.5*stripWidth,
                  &copper, lbl.c_str(), false, true, v);
    if (labelStrips) sb->SetLabel(lbl);
  }

  // Honeycomb on the outside.
  if (withHoneycomb)
    makeBox(geo, boxes, 0., yHc, 0.,
            detectorX*0.5, dHoneycomb*0.5, detectorZ*0.5,
            &honeycomb, (std::string(name) + "Honeycomb").c_str(), true);
}

// Thin wrappers kept for source compatibility.
inline void addTopPickupStrips(
    Garfield::GeometrySimple& geo, Garfield::MediumConductor& copper,
    Garfield::Medium& honeycomb, Garfield::Medium& mylar, const LayerY& L,
    std::vector<Garfield::SolidBox*>& boxes,
    bool weighting = false, int readoutStrip = -1)
{
  addPickupPlane(geo, copper, honeycomb, mylar, L, boxes, true,
                 weighting ? readoutStrip : -1);
}

inline void addBottomPickupStrips(
    Garfield::GeometrySimple& geo, Garfield::MediumConductor& copper,
    Garfield::Medium& honeycomb, Garfield::Medium& mylar, const LayerY& L,
    std::vector<Garfield::SolidBox*>& boxes,
    bool weighting = false, int readoutStrip = -1)
{
  addPickupPlane(geo, copper, honeycomb, mylar, L, boxes, false,
                 weighting ? readoutStrip : -1);
}

// ============================================================
// DRIFT GEOMETRY: graphite is CONDUCTING
// ============================================================

inline void buildDriftGeometry(
    Garfield::GeometrySimple& geo,
    Garfield::MediumMagboltz& gas,
    Garfield::Medium& glass,
    Garfield::Medium& honeycomb,
    Garfield::Medium& mylar,
    Garfield::Medium& spacer,
    Garfield::MediumConductor& graphite,
    Garfield::MediumConductor& copper,
    LayerY& L,
    std::vector<Garfield::SolidBox*>& boxes)
{
  L = computeLayerY();

  addTiledLayer(geo, boxes,
                centredY(0.5*(L.yGlsBotLo+L.yGlsBotHi), L), 0.5*dGlass,
                &glass, &glass, &glass, "BottomGlass");

  makeBox(geo, boxes, 0., centredY(0.5*(L.yGraBotLo+L.yGraBotHi), L), 0.,
          graphiteSpanX*0.5, dGraphite*0.5, graphiteSpanZ*0.5,
          &graphite, "GraphiteBottom", false, true, 0.0);

  addTiledLayer(geo, boxes,
                centredY(0.5*(L.yGasLo+L.yGasHi), L), 0.5*dGas,
                &gas, &spacer, &spacer, "Gas");

  makeBox(geo, boxes, 0., centredY(0.5*(L.yGraTopLo+L.yGraTopHi), L), 0.,
          graphiteSpanX*0.5, dGraphite*0.5, graphiteSpanZ*0.5,
          &graphite, "GraphiteTop", false, true, HV);

  addTiledLayer(geo, boxes,
                centredY(0.5*(L.yGlsTopLo+L.yGlsTopHi), L), 0.5*dGlass,
                &glass, &glass, &glass, "TopGlass");

  // Pickup planes are screened by the graphite: leave them out of the
  // drift solve unless explicitly requested (all strips 0 V if included).
  if (pickupInDriftSolve) {
    addPickupPlane(geo, copper, honeycomb, mylar, L, boxes, true,  -1);
    addPickupPlane(geo, copper, honeycomb, mylar, L, boxes, false, -1);
  }
}

// ============================================================
// WEIGHTING-FIELD GEOMETRY: graphite is DIELECTRIC
//
// readoutTop = true : strip `readoutStrip` of the TOP plane is at 1 V.
// readoutTop = false: strip `readoutStrip` of the BOTTOM plane is at 1 V.
// All other strips of both planes are at 0 V.
// ============================================================

// Common stack of the weighting geometry (graphite as dielectric).
inline void buildWeightingStack(
    Garfield::GeometrySimple& geo,
    Garfield::MediumMagboltz& gas,
    Garfield::Medium& glass,
    Garfield::Medium& honeycomb,
    Garfield::Medium& mylar,
    Garfield::Medium& spacer,
    Garfield::Medium& graphiteDielectric,
    Garfield::MediumConductor& copper,
    LayerY& L,
    std::vector<Garfield::SolidBox*>& boxes,
    const int readoutStrip, const bool readoutTop,
    const bool labelTop, const bool labelBottom)
{
  L = computeLayerY(weightingIncludeGraphite);

  addTiledLayer(geo, boxes,
                centredY(0.5*(L.yGlsBotLo+L.yGlsBotHi), L), 0.5*dGlass,
                &glass, &glass, &glass, "BottomGlass");

  if (weightingIncludeGraphite)
    makeBox(geo, boxes, 0., centredY(0.5*(L.yGraBotLo+L.yGraBotHi), L), 0.,
            graphiteSpanX*0.5, dGraphite*0.5, graphiteSpanZ*0.5,
            &graphiteDielectric, "GraphiteBottomDielectric", true);

  addTiledLayer(geo, boxes,
                centredY(0.5*(L.yGasLo+L.yGasHi), L), 0.5*dGas,
                &gas, &spacer, &spacer, "Gas");

  if (weightingIncludeGraphite)
    makeBox(geo, boxes, 0., centredY(0.5*(L.yGraTopLo+L.yGraTopHi), L), 0.,
            graphiteSpanX*0.5, dGraphite*0.5, graphiteSpanZ*0.5,
            &graphiteDielectric, "GraphiteTopDielectric", true);

  addTiledLayer(geo, boxes,
                centredY(0.5*(L.yGlsTopLo+L.yGlsTopHi), L), 0.5*dGlass,
                &glass, &glass, &glass, "TopGlass");

  addPickupPlane(geo, copper, honeycomb, mylar, L, boxes, true,
                 readoutTop ? readoutStrip : -1, weightingIncludeHoneycomb, labelTop);
  addPickupPlane(geo, copper, honeycomb, mylar, L, boxes, false,
                 readoutTop ? -1 : readoutStrip, weightingIncludeHoneycomb, labelBottom);
}

// ------------------------------------------------------------
// ONE strip at 1 V, all others 0 V (one solve per strip).
// readoutTop = true : strip `readoutStrip` of the TOP plane is at 1 V.
// readoutTop = false: strip `readoutStrip` of the BOTTOM plane is at 1 V.
// ------------------------------------------------------------
inline void buildWeightingGeometry(
    Garfield::GeometrySimple& geo,
    Garfield::MediumMagboltz& gas,
    Garfield::Medium& glass,
    Garfield::Medium& honeycomb,
    Garfield::Medium& mylar,
    Garfield::Medium& spacer,
    Garfield::Medium& graphiteDielectric,
    Garfield::MediumConductor& copper,
    LayerY& L,
    std::vector<Garfield::SolidBox*>& boxes,
    int readoutStrip = centreStrip,
    bool readoutTop = true)
{
  if (readoutStrip < 0 || readoutStrip >= nStrips)
    throw std::runtime_error("readoutStrip must be in [0, nStrips-1].");
  buildWeightingStack(geo, gas, glass, honeycomb, mylar, spacer,
                      graphiteDielectric, copper, L, boxes,
                      readoutStrip, readoutTop, false, false);
}

// ------------------------------------------------------------
// ALL strips in ONE solve. Every strip is a conductor at 0 V; the strips of
// the selected plane(s) carry the labels "TopStrip<k>" / "BottomStrip<k>"
// (k = 1..nStrips) and NOTHING ELSE is labelled. neBEM then derives one
// weighting field per label (1 V on that electrode, every other conductor
// grounded) from the single inverted influence matrix.
// ------------------------------------------------------------
inline std::vector<std::string> weightingElectrodeLabels(
    const bool labelTop, const bool labelBottom)
{
  std::vector<std::string> v;
  if (labelTop)
    for (int i = 0; i < nStrips; ++i) v.push_back("TopStrip" + std::to_string(i + 1));
  if (labelBottom)
    for (int i = 0; i < nStrips; ++i) v.push_back("BottomStrip" + std::to_string(i + 1));
  return v;
}

inline void buildWeightingGeometryLabelled(
    Garfield::GeometrySimple& geo,
    Garfield::MediumMagboltz& gas,
    Garfield::Medium& glass,
    Garfield::Medium& honeycomb,
    Garfield::Medium& mylar,
    Garfield::Medium& spacer,
    Garfield::Medium& graphiteDielectric,
    Garfield::MediumConductor& copper,
    LayerY& L,
    std::vector<Garfield::SolidBox*>& boxes,
    bool labelTop = true,
    bool labelBottom = true)
{
  struct LabelGuard {            // suppress labels on every non-strip solid
    bool old;
    LabelGuard() : old(labelSolids()) { labelSolids() = false; }
    ~LabelGuard() { labelSolids() = old; }
  } guard;
  buildWeightingStack(geo, gas, glass, honeycomb, mylar, spacer,
                      graphiteDielectric, copper, L, boxes,
                      -1, true, labelTop, labelBottom);
}

} // namespace RPCGeom
