"""Threshold scan on the existing events, with paired bootstrap uncertainties.

Timing: NINO leading-edge threshold 5, 10, 20 % of the median central-strip amplitude at the strip centre.
Cluster size: fraction of >=2 strips above 1, 3, 5, 10, 20 % of the median centre charge.
Position: charge centroid of strips above 1, 5, 10 % of the median centre charge (unshaped).
All other definitions as in an_nino.py / an_boot.py.
"""
import os as _os
# repository root (folder with CITATION.cff) and data folder ($RPC_DATA, default <repo>/data)
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_REPO = _HERE
while not _os.path.isfile(_os.path.join(_REPO, "CITATION.cff")) and _os.path.dirname(_REPO) != _REPO:
    _REPO = _os.path.dirname(_REPO)
DATA = _os.environ.get("RPC_DATA", _os.path.join(_REPO, "data"))
_os.chdir(_HERE)
import numpy as np, json, sys; sys.path.insert(0, '.')
from load import *
from scipy.signal import fftconvolve

B = 1000
rng = np.random.default_rng(20261211)
A = load(); E = A["elmer"]; nm = E["names"]; tg = E["tg"]; dt = tg[1] - tg[0]
TAU = 0.5
tt = np.arange(0, 15 * TAU, dt); h = (tt / TAU) ** 2 * np.exp(-tt / TAU); h = h / (h.max() / dt)
def nino(I): return fftconvolve(I, h[(None,) * (I.ndim - 1)], axes=-1)[..., :I.shape[-1]]
def crossings(S, thr):
    ab = S >= thr; n = S.shape[1]
    lead = np.full(S.shape[0], np.nan); trail = np.full(S.shape[0], np.nan)
    has = ab.any(1); i = np.argmax(ab, 1); j = n - 1 - np.argmax(ab[:, ::-1], 1)
    for k in np.where(has)[0]:
        a = i[k]
        if a > 0: y0, y1 = S[k, a - 1], S[k, a]; lead[k] = tg[a - 1] + (thr - y0) / (y1 - y0) * dt
        b = j[k]
        if b < n - 1: y0, y1 = S[k, b], S[k, b + 1]; trail[k] = tg[b] + (thr - y0) / (y1 - y0) * dt
    return lead, trail
def hw(x): a, b = np.quantile(x, [.16, .84]); return (b - a) / 2
def err(s): a, b = np.nanquantile(s, [.16, .84]); return float((b - a) / 2)
def summ(v, s): return [float(v), err(s)]

SH = {m: nino(-A[m]["wf"][:, :, 0, :].astype(float)) for m in M}
RAW = {m: -A[m]["wf"][:, :, 0, :].astype(float) for m in M}
POS3 = ["centre", "strip_edge", "gap_centre"]
IDX = {(c, p): np.where((E["case"] == c) & (E["position"] == p))[0] for c in ORDER for p in POS3 + ["uniform_x"]}
DRAW = {p: rng.integers(0, len(IDX[(ORDER[0], p)]), (B, len(IDX[(ORDER[0], p)]))) for p in POS3 + ["uniform_x"]}
out = {"B": B, "timing": {}, "cluster": {}, "position": {}}

TFR = (0.05, 0.10, 0.20)
for c in ORDER:
    cen = IDX[(c, "centre")]; a50 = np.median(SH["elmer"][cen, 0].max(1))
    for p in POS3:
        sel = IDX[(c, p)]; n = len(sel)
        for fr in TFR:
            T = {}; W = {}
            for m in M:
                lead, trail = crossings(SH[m][sel, 0], fr * a50); T[m] = lead; W[m] = trail - lead
            OK = {m: ~np.isnan(T[m]) & ~np.isnan(W[m]) for m in M}
            def st(ix):
                v = {}; cf = {}
                for m in M:
                    o = OK[m][ix]; t = T[m][ix][o]; w = W[m][ix][o]
                    cf[m] = np.polyfit(w, t, 2); v[f"{m}_sigwc"] = hw(t - np.polyval(cf[m], w)); v[f"{m}_sig"] = hw(t)
                for m in M[1:]:
                    both = OK[m][ix] & OK["elmer"][ix]
                    v[f"{m}_dt"] = np.median(T[m][ix][both] - T["elmer"][ix][both])
                    v[f"{m}_dsigwc"] = v[f"{m}_sigwc"] - v["elmer_sigwc"]
                    v[f"{m}_dt_wc"] = np.median((T[m][ix] - np.polyval(cf["elmer"], W[m][ix]))[both] - (T["elmer"][ix] - np.polyval(cf["elmer"], W["elmer"][ix]))[both])
                return v
            v0 = st(np.arange(n)); bs = [st(ix) for ix in DRAW[p]]
            r = {k: summ(v0[k], np.array([b[k] for b in bs])) for k in v0}
            for m in M: r[f"{m}_eff"] = float(OK[m].mean())
            out["timing"][f"{c}|{p}|{fr}"] = r
    print("timing", c, flush=True)

CFR = (0.01, 0.03, 0.05, 0.10, 0.20)
for c in ORDER:
    N = LAY[c][0]; cen = IDX[(c, "centre")]
    ms = (E["meta"][cen, nm.index("main_strip")] - 1).astype(int); qref = np.median(-E["q"][cen, ms, 0])
    for p in ("strip_edge", "gap_centre"):
        sel = IDX[(c, p)]
        for fr in CFR:
            F = {m: ((-A[m]["q"][sel, :N, 0]) > fr * qref).sum(1) >= 2 for m in M}
            r = {m: summ(F[m].mean(), F[m][DRAW[p]].mean(1)) for m in M}
            for m in M[1:]:
                d = F[m].astype(float) - F["elmer"]; r[f"{m}_diff"] = summ(d.mean(), d[DRAW[p]].mean(1))
            out["cluster"][f"{c}|{p}|{fr}"] = r

PFR = (0.01, 0.05, 0.10)
for c in ORDER:
    N, w, g = LAY[c]; pch = w + g; cen = IDX[(c, "centre")]
    qref = np.median(RAW["elmer"][cen, 0].sum(1) * dt)
    sel = IDX[(c, "uniform_x")]; x0 = E["meta"][sel, nm.index("x0")]
    ms = E["meta"][sel, nm.index("main_strip")].astype(int) - 1
    xcm = (ms - (N - 1) / 2) * pch; xs = np.stack([xcm, xcm - pch, xcm + pch], 1)
    valid = np.stack([np.ones(len(sel), bool), ms - 1 >= 0, ms + 1 <= N - 1], 1)
    D = DRAW["uniform_x"]
    for fr in PFR:
        R2 = {}
        for m in M:
            q = RAW[m][sel].sum(2) * dt * valid; fq = q > fr * qref; Qw = np.where(fq, q, 0)
            with np.errstate(invalid="ignore"): x_q = (Qw * xs).sum(1) / Qw.sum(1)
            R2[m] = np.where(fq.any(1), (x_q - x0) ** 2, np.nan)
        rms = lambda a, ix: 10 * np.sqrt(np.nanmean(a[ix], axis=-1))
        r = {m: summ(rms(R2[m], slice(None)), rms(R2[m], D)) for m in M}
        for m in M[1:]: r[f"{m}_ratio"] = summ(rms(R2[m], slice(None)) / rms(R2["elmer"], slice(None)), rms(R2[m], D) / rms(R2["elmer"], D))
        out["position"][f"{c}|{fr}"] = r

json.dump(out, open("thr.json", "w"), indent=1)
f = lambda a, s=1, d=2: f"{s*a[0]:.{d}f}±{s*a[1]:.{d}f}"
print("\nNINO sigma_t ToT-corrected (ns), Elmer, thresholds 5/10/20 %  | PP dt (ns) 5/10/20 | PP dt_wc 5/10/20 | PP dsigwc (ps) | eff E 20%")
for c in ORDER:
    for p in POS3:
        R = [out["timing"][f"{c}|{p}|{fr}"] for fr in TFR]
        print(f"{c} {p:11s}", " ".join(f(r["elmer_sigwc"]) for r in R), "|", " ".join(f(r["paraplate_dt"]) for r in R), "|",
              " ".join(f(r["paraplate_dt_wc"]) for r in R), "|", " ".join(f(r["paraplate_dsigwc"], 1000, 0) for r in R), "| NBdt", " ".join(f(r["nebem2_dt"], 1000, 0) for r in R), "| eff", f"{R[2]['elmer_eff']:.2f}/{R[2]['paraplate_eff']:.2f}")
print("\nCLUSTER f2 strip edge, Elmer / ParaPlate at 1/3/5/10/20 %")
for c in ORDER:
    print(c, " | ".join(f"{fr}: {f(out['cluster'][f'{c}|strip_edge|{fr}']['elmer'])} / {f(out['cluster'][f'{c}|strip_edge|{fr}']['paraplate'])}" for fr in CFR))
print("CLUSTER f2 gap centre, Elmer / ParaPlate")
for c in ORDER:
    print(c, " | ".join(f"{fr}: {f(out['cluster'][f'{c}|gap_centre|{fr}']['elmer'])} / {f(out['cluster'][f'{c}|gap_centre|{fr}']['paraplate'])}" for fr in CFR))
print("\nPOSITION rms Elmer (mm) and PP/E ratio at 1/5/10 % ; neBEM ratio")
for c in ORDER:
    print(c, " | ".join(f"{fr}: {f(out['position'][f'{c}|{fr}']['elmer'])} P {f(out['position'][f'{c}|{fr}']['paraplate_ratio'])} N {f(out['position'][f'{c}|{fr}']['nebem2_ratio'])}" for fr in PFR))
