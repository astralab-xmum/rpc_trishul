#!/usr/bin/env python3
"""Compare a neBEM centre-strip weighting map with the Elmer map of the same case.

    elmer_check.py <nebem_map.dat> <elmer_map.dat> <width> <gap> [--tol PCT]

dW(x) = Vw(y=+0.1) - Vw(y=-0.1) across the gas gap at z = 2.2 cm (as in the
convergence deck). Prints
    d_centre% d_edge% d_gap% rms_Vw
d_* are relative differences of dW at x = 0, w/2 and w/2 + g/2 (nearest grid node);
rms_Vw is the rms of Vw(neBEM) - Vw(Elmer) over the gas.
Exit 0 if max(|d_edge|, |d_gap|, |d_centre|) <= tol (default: always 0, informational).
"""
import argparse, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stripio import Map


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("nebem"); ap.add_argument("elmer")
    ap.add_argument("width", type=float); ap.add_argument("gap", type=float)
    ap.add_argument("--tol", type=float, default=None)
    ap.add_argument("--maponly", action="store_true", help="print only rms and max |dVw| over the gas (any strip)")
    a = ap.parse_args()
    N, E = Map(a.nebem), Map(a.elmer)
    if N.V.shape != E.V.shape:
        print("nan nan nan nan"); sys.exit(1)
    if a.maponly:
        d = N.V[E.act] - E.V[E.act]
        print(f"rms {np.sqrt(np.mean(d**2)):.4f} max|dVw| {np.abs(d).max():.3f} Vw {N.V[E.act].min():.3f}..{N.V[E.act].max():.3f}")
        return
    iz = int(np.abs(E.z - 2.2).argmin())
    it, ib = int(np.abs(E.y - 0.1).argmin()), int(np.abs(E.y + 0.1).argmin())
    dN = N.V[:, it, iz] - N.V[:, ib, iz]
    dE = E.V[:, it, iz] - E.V[:, ib, iz]
    out = []
    for x in (0.0, a.width / 2, a.width / 2 + a.gap / 2):
        i = int(np.abs(E.x - x).argmin())
        out.append(100.0 * (dN[i] / dE[i] - 1.0) if abs(dE[i]) > 1e-9 else float("nan"))
    act = E.act
    rms = float(np.sqrt(np.mean((N.V[act] - E.V[act]) ** 2)))
    print(" ".join(f"{v:+.2f}" for v in out) + f" {rms:.3g}")
    if a.tol is not None and not (np.nanmax(np.abs(out)) <= a.tol):
        sys.exit(1)


if __name__ == "__main__":
    main()
