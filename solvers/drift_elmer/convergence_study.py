#!/usr/bin/env python3
"""Mesh/discretisation convergence of ONE method: how much do the features change with the resolution parameter?
  python3 convergence_study.py --kind drift     --param hGas --values 0.10 0.07 0.05 --files e1.dat e2.dat e3.dat
  python3 convergence_study.py --kind weighting --plane top --strip 2 --param RPC_ELEM --values 1.0 0.5 0.35 --files a.dat b.dat c.dat
Values must be listed from COARSE to FINE. Differences are relative to the finest entry; with 3 values of a constant
refinement ratio a Richardson estimate (order p, extrapolated value) is also given."""
import argparse, csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rpcio import Map, StripView
from features import drift_features, strip_features

KEYS = {"drift": ["D1 Ey_bulk_mid [V/cm]", "D3 V_mid_bulk [V]", "D4 edge_x95 [cm]", "D4 Ey/Ebulk at |x|=4.5 [-]", "D5 Ey/Ebulk at x=0.00,z=0 [-]", "D8 mirror_x Ey rms [%]"],
        "weighting": ["W1 Vw(y=0) centre-line", "W2 Ew,y(mid-gap) centre-line [1/cm]", "W3 dW = Vw(+0.1)-Vw(-0.1)", "W4 Vw(t-c=+-1.4) mid-gap",
                      "W4 Vw(t-c=+-3.0) mid-gap", "W4 width at 50% of peak [cm]", "W7 Ew,y/plateau at |s|=0.0", "W8 mirror_s Vw rms"]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kind", choices=["drift", "weighting"], required=True)
    ap.add_argument("--plane", default="top"); ap.add_argument("--strip", type=int, default=2)
    ap.add_argument("--param", required=True); ap.add_argument("--values", nargs="+", type=float, required=True)
    ap.add_argument("--files", nargs="+", required=True); ap.add_argument("--out", default="conv_out")
    a = ap.parse_args()
    assert len(a.values) == len(a.files)
    os.makedirs(a.out, exist_ok=True)
    F = []
    for fn in a.files:
        M = Map(fn)
        F.append(drift_features(M)[0] if a.kind == "drift" else strip_features(StripView(M, a.plane, a.strip))[0])
    keys = [k for k in KEYS[a.kind] if k in F[0]]
    rows = []
    print(f"{'feature':44}" + "".join(f"{v:>12g}" for v in a.values) + "   | diff of each entry to the finest (%)")
    for k in keys:
        v = np.array([f[k] for f in F]); fine = v[-1]
        pct = 100 * (v - fine) / abs(fine) if fine else np.full_like(v, np.nan)
        print(f"{k:44}" + "".join(f"{x:12.5g}" for x in v) + "   | " + " ".join(f"{x:+.3g}" for x in pct[:-1]))
        r = {"feature": k, **{f"{a.param}={x:g}": y for x, y in zip(a.values, v)}}
        if len(v) >= 3:
            d1, d2 = v[-3] - v[-2], v[-2] - v[-1]
            ratio = a.values[-3] / a.values[-2]
            if d1 * d2 > 0 and abs(d2) > 0 and abs(d1) > abs(d2) and abs(ratio - a.values[-2] / a.values[-1]) < 0.15 * ratio:
                p = np.log(d1 / d2) / np.log(ratio)
                r["Richardson order p"], r["extrapolated"] = p, v[-1] - d2 / (ratio ** p - 1)
                print(f"{'':44}   Richardson: order p = {p:.2f}, extrapolated = {r['extrapolated']:.6g} ({100*(r['extrapolated']/fine-1):+.3g} % from finest)")
        rows.append(r)
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(f"{a.out}/convergence_{a.kind}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); [w.writerow(r) for r in rows]
    n = len(keys); fig, ax = plt.subplots(2, (n + 1) // 2, figsize=(4 * ((n + 1) // 2), 7), squeeze=False)
    for i, k in enumerate(keys):
        x = ax[i % 2, i // 2]; v = np.array([f[k] for f in F]); x.plot(a.values, v, "o-"); x.set_title(k, fontsize=8); x.set_xlabel(a.param); x.grid(alpha=.3)
    fig.tight_layout(); fig.savefig(f"{a.out}/convergence_{a.kind}.png", dpi=120)
    print(f"wrote {a.out}/convergence_{a.kind}.csv/.png")


if __name__ == "__main__":
    main()
