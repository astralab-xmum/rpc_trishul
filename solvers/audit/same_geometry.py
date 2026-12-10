#!/usr/bin/env python3
"""Check that two box dumps describe the same physical geometry: same material (conductor/eps/potential)
at 200k random points (and at points near every layer interface), and no overlapping boxes."""
import sys, numpy as np
def load(fn):
    rows = [l.split() for l in open(fn) if not l.startswith("#")]
    c = np.array([[float(v) for v in r[1:7]] for r in rows]); m = np.array([[float(r[7]), float(r[8]), float(r[9])] for r in rows])
    return c[:, :3], c[:, 3:], m
def lookup(P, C, H, M):
    out = np.full((len(P), 3), np.nan); cnt = np.zeros(len(P), int)
    for c, h, m in zip(C, H, M):
        inside = np.all(np.abs(P - c) < h - 1e-9, axis=1)
        out[inside] = m; cnt += inside
    return out, cnt
A, B = [load(f) for f in sys.argv[1:3]]
rng = np.random.default_rng(1)
lo = np.minimum((A[0] - A[1]).min(0), (B[0] - B[1]).min(0)); hi = np.maximum((A[0] + A[1]).max(0), (B[0] + B[1]).max(0))
P = rng.uniform(lo, hi, (200000, 3))
ys = np.unique(np.round(np.r_[A[0][:, 1] - A[1][:, 1], A[0][:, 1] + A[1][:, 1]], 7))
Q = rng.uniform(lo, hi, (len(ys) * 4000, 3)); Q[:, 1] = np.repeat(ys, 4000) + rng.choice([-1, 1], len(Q)) * 5e-5 * rng.uniform(0.1, 1, len(Q))
P = np.r_[P, Q]
ma, ca = lookup(P, *A); mb, cb = lookup(P, *B)
same = np.all(np.isclose(np.nan_to_num(ma, nan=-9), np.nan_to_num(mb, nan=-9)), axis=1)
print(f"points {len(P)}: material differs at {np.sum(~same)}; overlaps: A {np.sum(ca > 1)}, B {np.sum(cb > 1)}")
sys.exit(0 if same.all() and ca.max() <= 1 and cb.max() <= 1 else 1)
