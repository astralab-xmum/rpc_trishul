#pragma once
namespace Garfield {
struct Medium { double eps = 1.; virtual ~Medium() {}
  void SetDielectricConstant(double e) { eps = e; } double GetDielectricConstant() const { return eps; }
  virtual bool IsConductor() const { return false; } };
}
