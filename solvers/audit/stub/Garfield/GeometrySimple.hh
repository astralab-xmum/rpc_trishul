#pragma once
#include <cstdio>
#include <vector>
#include "Garfield/SolidBox.hh"
#include "Garfield/Medium.hh"
namespace Garfield {
struct GeometrySimple { std::vector<std::pair<SolidBox*, Medium*>> s;
  void AddSolid(Solid* b, Medium* m) { s.push_back({static_cast<SolidBox*>(b), m}); }
  void Dump(const char* fn) const { FILE* f = std::fopen(fn, "w");
    std::fprintf(f, "# label cx cy cz hx hy hz conductor eps potential\n");
    for (auto& p : s) { auto* b = p.first; const bool cond = p.second && p.second->IsConductor();
      std::fprintf(f, "%s %.9g %.9g %.9g %.9g %.9g %.9g %d %.6g %.6g\n", b->label.empty() ? "-" : b->label.c_str(),
        b->c[0], b->c[1], b->c[2], b->h[0], b->h[1], b->h[2], cond ? 1 : 0, p.second ? p.second->eps : 1., b->v); }
    std::fclose(f); } };
}
