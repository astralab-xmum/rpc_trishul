#!/usr/bin/env python3
"""Error metrics of one neBEM centre-strip map against the Elmer map of the same layout
(same definitions as common/ladder_analysis.py).

    nebem_metrics.py <nebem_map> <elmer_map> <n> <width> <gap> [strip k, 1-based; default: centre strip]

Prints one line of key=value:
  L2, Linf     rms / max of (dVw - dVw_E) / plateau over |x| < 2.5, 1 < |z| < 4 cm (in %)
  band         the same rms within 0.15 cm of a strip edge (in %)
  d_centre, d_edge, d_gap   relative difference of dVw at z = 2.25 cm (in %)
  vmin, vmax   extrema of Vw in the gas (vmaxE: Elmer)
  mirror       rms of Vw(x) - Vw(-x) relative to the plateau (centre strip only; other strips: nan)
For strip k the plateau and the three positions are taken about the strip centre x_k.
  class        stable | degraded | broken  (broken if vmin < -0.10, vmax > vmaxE + 0.10 or mirror > 0.02;
               degraded if vmin < -0.01 or mirror > 0.004)
dVw = Vw(y = +0.1) - Vw(y = -0.1) across the gas.
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stripio import Map

Z0 = 2.25


def planes(m):
    it, ib = int(np.abs(m.y - 0.1).argmin()), int(np.abs(m.y + 0.1).argmin())
    return (m.V[:, it, :] - m.V[:, ib, :]).astype(float), m.act[:, int(np.abs(m.y).argmin()), :]


def main():
    fn, fe, n, w, g = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
    k = int(sys.argv[6]) if len(sys.argv) > 6 else (n + 1) // 2
    m, ref = Map(fn), Map(fe)
    if m.V.shape != ref.V.shape:
        print("error=grid_mismatch class=failed"); return 1
    p = w + g
    d, act = planes(m); dE, _ = planes(ref)
    X, Zg = np.meshgrid(ref.x, ref.z, indexing="ij")
    central = act & (np.abs(X) < 2.5) & (np.abs(Zg) > 1.0) & (np.abs(Zg) < 4.0)
    edges = np.array([(k - (n - 1) / 2) * p + s * w / 2 for k in range(n) for s in (-1, 1)])
    band = central & (np.min(np.abs(X[..., None] - edges[None, None, :]), axis=-1) < 0.15)
    iz = int(np.abs(ref.z - Z0).argmin())
    xk = (k - (n + 1) / 2) * p
    pl = dE[int(np.abs(ref.x - xk).argmin()), iz]
    e = (d - dE) / pl
    V = np.where(m.act, m.V, np.nan); VE = np.where(ref.act, ref.V, np.nan)
    r = dict(L2=100 * float(np.sqrt(np.mean(e[central] ** 2))), Linf=100 * float(np.max(np.abs(e[central]))),
             band=100 * float(np.sqrt(np.mean(e[band] ** 2))),
             vmin=float(np.nanmin(V)), vmax=float(np.nanmax(V)), vmaxE=float(np.nanmax(VE)),
             mirror=float(np.sqrt(np.nanmean((V - V[::-1]) ** 2)) / pl) if 2 * k == n + 1 else float("nan"))
    for name, x in (("d_centre", xk), ("d_edge", xk + w / 2), ("d_gap", xk + w / 2 + g / 2)):
        i = int(np.abs(ref.x - x).argmin())
        r[name] = 100 * (d[i, iz] / dE[i, iz] - 1) if abs(dE[i, iz]) > 1e-9 else float("nan")
    if not np.isfinite(r["vmin"]) or r["vmin"] < -0.10 or r["vmax"] > r["vmaxE"] + 0.10 or r["mirror"] > 0.02:  # nan mirror compares False
        r["class"] = "broken"
    elif r["vmin"] < -0.01 or r["mirror"] > 0.004:
        r["class"] = "degraded"
    else:
        r["class"] = "stable"
    print(" ".join(f"{k}={v:.4g}" if isinstance(v, float) else f"{k}={v}" for k, v in r.items()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
