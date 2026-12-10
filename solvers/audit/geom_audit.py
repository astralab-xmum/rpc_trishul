#!/usr/bin/env python3
"""Audit of a neBEM box geometry (dump from audit/dump.cc) for discretisation artifacts.

    geom_audit.py <dump.txt> <element_size_cm> [--thin 0.06] [--name text]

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
ap.add_argument("dump"); ap.add_argument("e", type=float)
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

def nseg(L): return max(1, min(100, int(L / E))) if L > 1e-6 else 1
def grid(c):
    nu, nv = nseg(c[1] - c[0]), nseg(c[3] - c[2])
    return [c[0] + (c[1] - c[0]) * k / nu for k in range(nu + 1)], [c[2] + (c[3] - c[2]) * k / nv for k in range(nv + 1)]
nel = sum(nseg(c[1] - c[0]) * nseg(c[3] - c[2]) for pl in prims.values() for c in pl)
aspect = max(max((c[1] - c[0]) / max(nseg(c[1] - c[0]), 1), (c[3] - c[2]) / max(nseg(c[3] - c[2]), 1)) /
             min((c[1] - c[0]) / max(nseg(c[1] - c[0]), 1), (c[3] - c[2]) / max(nseg(c[3] - c[2]), 1))
             for pl in prims.values() for c in pl)

# thin layers
thin = []
keys = sorted(prims)
for k1, k2 in itertools.combinations(keys, 2):
    if k1[0] != k2[0]: continue
    d = abs(k1[1] - k2[1])
    if not (1e-6 < d < a.thin): continue
    for A, B in ((k1, k2), (k2, k1)):
        rmin, npt, nbad = math.inf, 0, 0
        for ca in prims[A]:
            ua, va = grid(ca)
            cu = [(p + q) / 2 for p, q in zip(ua, ua[1:])]; cv = [(p + q) / 2 for p, q in zip(va, va[1:])]
            for cb in prims[B]:
                o = ov(ca, cb)
                if not o: continue
                ub, vb = grid(cb)
                for ix, x in enumerate(cu):
                    if not (o[0] < x < o[1]): continue
                    dx = min(abs(x - u) for u in ub); hx = 0.5 * (ua[ix + 1] - ua[ix])
                    for iy, y in enumerate(cv):
                        if not (o[2] < y < o[3]): continue
                        dy = min(abs(y - v) for v in vb); hy = 0.5 * (va[iy + 1] - va[iy])
                        r = min(dx, dy) / d
                        # misaligned: a facing element edge is closer than this element's own edge
                        bad_ = (dx < hx - 1e-6 or dy < hy - 1e-6) and r < 2
                        npt += 1; nbad += bad_; rmin = min(rmin, r)
        if npt: thin.append((A, B, d, npt, nbad, rmin))

ax = "xyz"
print(f"== {a.name}  e = {E} cm  ({len(solids)} solids, {sum(len(v) for v in prims.values())} active pieces, ~{nel} elements, max element aspect {aspect:.0f})")
print("contacts: " + ", ".join(f"{k} {v}" for k, v in sorted(contacts.items())))
for k in ("HOLE", "SPLIT"):
    for s in sorted(set(bad[k]))[:6]: print(f"   {k}: {s}")
    if len(set(bad[k])) > 6: print(f"   ... {len(set(bad[k])) - 6} more {k}")
if thin:
    print("thin layers (collocation points on A vs element edges on B):")
    agg = defaultdict(lambda: [0, 0, math.inf, 0])
    for A, B, d, npt, nbad, rmin in thin:
        kk = (A[0], round(min(A[1], B[1]), 4), round(max(A[1], B[1]), 4), round(d * 1e4))
        g = agg[kk]; g[0] += npt; g[1] += nbad; g[2] = min(g[2], rmin)
    for (axi, lo, hi, dum), (npt, nbad, rmin, _) in sorted(agg.items(), key=lambda t: (t[0][0], t[0][1])):
        print(f"   {ax[axi]} = {lo:+.4f} .. {hi:+.4f}  ({dum:3d} um): points {npt:6d}, offset & r<2: {nbad:5d} ({100*nbad/npt:5.1f} %), min r {rmin:6.2f}"
              f"{'   ALIGNED' if nbad == 0 else '   MISALIGNED'}")
