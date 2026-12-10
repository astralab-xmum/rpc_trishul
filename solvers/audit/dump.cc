// Dumps the solids that RPCGeom.hh builds (recording stub, no Garfield needed).
//   ./dump <out_prefix>   -> <prefix>_wt.txt (weighting, top centre strip at 1 V), <prefix>_drift.txt
#include <string>
#include "Garfield/GeometrySimple.hh"
#include "Garfield/MediumConductor.hh"
#include "Garfield/MediumMagboltz.hh"
#include "RPCGrid.hh"
using namespace Garfield; using namespace RPCGeom; using namespace RPCGrid;
int main(int, char** argv) {
  const std::string p = argv[1];
  MediumMagboltz gas; Medium glass, mylar, honey, spacer, grW; MediumConductor cu, gra;
  glass.SetDielectricConstant(epsGlass); mylar.SetDielectricConstant(epsMylar);
  honey.SetDielectricConstant(epsHoney); spacer.SetDielectricConstant(epsSpacer); grW.SetDielectricConstant(epsGraphiteWt);
  { GeometrySimple g; std::vector<SolidBox*> b; LayerY L;
    buildWeightingGeometry(g, gas, glass, honey, mylar, spacer, grW, cu, L, b, centreStrip, true); g.Dump((p + "_wt.txt").c_str()); }
  { GeometrySimple g; std::vector<SolidBox*> b; LayerY L;
    buildDriftGeometry(g, gas, glass, honey, mylar, spacer, gra, cu, L, b); g.Dump((p + "_drift.txt").c_str()); }
}
