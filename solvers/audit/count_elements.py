#!/usr/bin/env python3
"""Number of neBEM boundary elements of a box geometry (dump from audit/dump.cc) for a list of element sizes.

    count_elements.py <dump.txt> <element_size_cm> --elist 0.30,0.25,0.20
Prints JSON {size: [elements, largest in-plane element size]}. Used by nebem/run_v2.sh to predict memory.
The face handling below follows geom_audit.py:

Emulates the two steps of ComponentNeBem3d::Initialise that depend on the geometry:
 1. coplanar faces of different solids are cut into common pieces (EliminateOverlaps);
 2. every resulting piece is meshed on its own, floor(L / e) (>= 1) elements per edge.
Reports
 * contacts: touching coplanar faces that are identical / partly overlapping /
   one INSIDE the other (the remainder has a hole: TraceOverlap cannot trace it) /
   splitting the other into two disconnected parts;
 * thin layers: pairs of parallel active surfaces closer than --thin; for each, how
   close collocation points come to element edges on the facing surface (r = in-plane
   distance / separation; r < 2 means the point sees the edge singularity of the facing
   element; a point is counted when the facing edge is closer than the point's own
   element edge, i.e. the grids are offset; aligned grids give r = h / (2 * separation));
 * element count of the active surfaces.
"""
import argparse, itertools, math, sys
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("dump"); ap.add_argument("e", type=float); ap.add_argument("--elist", default="")
ap.add_argument("--thin", type=float, default=0.06); ap.add_argument("--name", default="")
a = ap.parse_args()
E = a.e; TOL = 1e-7
solids = []
for l in open(a.dump):
    if l.startswith("#"): continue
    f = l.split()
    solids.append(dict(label=f[0], c=list(map(float, f[1:4])), h=list(map(float, f[4:7])),
                       cond=int(f[7]), eps=float(f[8]), v=float(f[9])))

def r7(x): return round(x / TOL) * TOL
faces = []          # (axis, coord, (u0,u1,v0,v1), solid, side)
for i, s in enumerate(solids):
    for ax in range(3):
        o = [k for k in range(3) if k != ax]
        rect = (s["c"][o[0]] - s["h"][o[0]], s["c"][o[0]] + s["h"][o[0]],
                s["c"][o[1]] - s["h"][o[1]], s["c"][o[1]] + s["h"][o[1]])
        for side in (-1, 1):
            faces.append((ax, r7(s["c"][ax] + side * s["h"][ax]), rect, i, side))
planes = defaultdict(list)
for f in faces: planes[(f[0], f[1])].append(f)

def ov(r1, r2):
    u0, u1 = max(r1[0], r2[0]), min(r1[1], r2[1]); v0, v1 = max(r1[2], r2[2]), min(r1[3], r2[3])
    return (u0, u1, v0, v1) if u1 - u0 > TOL and v1 - v0 > TOL else None
def same(r1, r2): return all(abs(p - q) < 1e-6 for p, q in zip(r1, r2))

def kind(big, o):   # how the overlap o sits in face `big`
    t = [abs(o[0] - big[0]) < 1e-6, abs(o[1] - big[1]) < 1e-6, abs(o[2] - big[2]) < 1e-6, abs(o[3] - big[3]) < 1e-6]
    if all(t): return "covered"
    if not any(t): return "HOLE"
    if t == [True, True, False, False] or t == [False, False, True, True]: return "SPLIT"
    return "partial"

def medium(i):
    s = solids[i]
    return ("C", s["v"]) if s["cond"] else ("D", s["eps"])
def active(m1, m2):            # m2 None = background (eps 1)
    if m2 is None: m2 = ("D", 1.0)
    if m1[0] == "C" and m2[0] == "C": return abs(m1[1] - m2[1]) > 1e-9
    if m1[0] == "C" or m2[0] == "C": return True
    return abs(m1[1] - m2[1]) > 1e-9

contacts = defaultdict(int); bad = defaultdict(list)
prims = defaultdict(list)       # (axis, coord) -> list of rects of active primitives
for key, fl in planes.items():
    n = len(fl)
    over = defaultdict(list)
    for i, j in itertools.combinations(range(n), 2):
        fi, fj = fl[i], fl[j]
        if fi[3] == fj[3]: continue
        o = ov(fi[2], fj[2])
        if not o: continue
        over[i].append(j); over[j].append(i)
        if same(fi[2], fj[2]): contacts["identical"] += 1; continue
        ki, kj = kind(fi[2], o), kind(fj[2], o)
        worst = "HOLE" if "HOLE" in (ki, kj) else "SPLIT" if "SPLIT" in (ki, kj) else "partial"
        contacts[worst] += 1
        if worst != "partial":
            bad[worst].append(f"{solids[fi[3]]['label']} / {solids[fj[3]]['label']}  (axis {key[0]}, at {key[1]:+.4f})")
    # primitives: each face refined by the lines of the faces it touches; a cell shared by two faces once
    seen = set()
    for i, f in enumerate(fl):
        us = {f[2][0], f[2][1]}; vs = {f[2][2], f[2][3]}
        for j in over[i]:
            r = fl[j][2]
            for u in r[:2]:
                if f[2][0] < u < f[2][1]: us.add(u)
            for v in r[2:]:
                if f[2][2] < v < f[2][3]: vs.add(v)
        us, vs = sorted({round(u, 7) for u in us}), sorted({round(v, 7) for v in vs})
        for (u0, u1), (v0, v1) in itertools.product(zip(us, us[1:]), zip(vs, vs[1:])):
            cell = (u0, u1, v0, v1)
            if cell in seen or u1 - u0 < 1e-6 or v1 - v0 < 1e-6: continue
            seen.add(cell)
            other = None
            for j in over[i]:
                if ov(fl[j][2], cell) and fl[j][3] != f[3]: other = medium(fl[j][3]); break
            if active(medium(f[3]), other): prims[key].append(cell)


import json
def nseg_e(L, e): return max(1, min(100, int(L / e))) if L > 1e-6 else 1
res = {}
for e in [float(x) for x in a.elist.split(",")]:
    N = 0; hmax = 0.0
    for key, pl in prims.items():
        for c in pl:
            nu, nv = nseg_e(c[1] - c[0], e), nseg_e(c[3] - c[2], e)
            N += nu * nv
            if key[0] == 1 and abs(key[1]) < 0.45:   # horizontal faces of the stack: in-plane element size
                hmax = max(hmax, (c[1] - c[0]) / nu, (c[3] - c[2]) / nv)
    res[e] = (N, hmax)
print(json.dumps(res))
