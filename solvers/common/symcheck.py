#!/usr/bin/env python3
"""Quality check of one neBEM weighting map of the CENTRE strip (strip (N+1)/2, at x = 0).

    symcheck.py <map.dat> [--tol 0.005] [--vmin -0.02] [--vmax 1.02]

The geometry is mirror-symmetric in t (across the strips) and s (along them),
so for the centre strip  Vw(t,s) = Vw(-t,s) = Vw(t,-s).  The convergence study
showed that some neBEM element sizes give an asymmetric panel layout and with it
weighting potentials outside [0, 1]. This script prints
    mirror_t_rms mirror_s_rms vw_min vw_max score
and exits 0 if  max(mirror rms) < tol  and  vmin <= Vw <= vmax  in the gas, else 1.
score = max(mirror rms) is used to pick the least-bad mesh if none passes.
"""
import argparse, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stripio import Map


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("map")
    ap.add_argument("--tol", type=float, default=0.005)
    ap.add_argument("--vmin", type=float, default=-0.02)
    ap.add_argument("--vmax", type=float, default=1.02)
    a = ap.parse_args()
    M = Map(a.map)
    V, act = M.V, M.act
    out = []
    for flip in (lambda q: q[::-1], lambda q: q[:, :, ::-1]):
        both = act & flip(act)
        out.append(float(np.sqrt(np.mean((V - flip(V))[both] ** 2))))
    g = V[act]
    vmin, vmax = float(g.min()), float(g.max())
    score = max(out)
    print(f"{out[0]:.6g} {out[1]:.6g} {vmin:.6g} {vmax:.6g} {score:.6g}")
    ok = score < a.tol and vmin >= a.vmin and vmax <= a.vmax
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
