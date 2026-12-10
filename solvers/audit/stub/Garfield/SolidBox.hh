#pragma once
#include <string>
namespace Garfield {
struct Solid { int bc = 0; double v = 0.; std::string label; virtual ~Solid() {}
  void SetBoundaryDielectric() { bc = 1; } void SetBoundaryPotential(double p) { bc = 2; v = p; }
  void SetLabel(const std::string& s) { label = s; } };
struct SolidBox : Solid { double c[3], h[3];
  SolidBox(double x, double y, double z, double hx, double hy, double hz) : c{x, y, z}, h{hx, hy, hz} {} };
}
