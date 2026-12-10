"""Bootstrap uncertainties for the timing, position and cluster-size results.

Events are resampled with replacement (B resamples).  The same event indices are used
for all solvers and for all layouts at a given track position: every solver and every
layout sees the same avalanches (paired seeds), so differences between solvers and
between layouts are evaluated pair by pair.  Every fitted correction (time walk) is
refitted inside each resample.  Uncertainty = half the 16-84 % width of the resampled
values ("1 sigma").  Definitions of all observables are identical to an_nino.py,
an_cluster.py and an_charge.py.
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

B = 2000
rng = np.random.default_rng(20261210)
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
def walk_sig(t, w):
    cf = np.polyfit(w, t, 2); return hw(t - np.polyval(cf, w)), cf
def err(s): a, b = np.nanquantile(s, [.16, .84]); return float((b - a) / 2)
def summ(v, s): return [float(v), err(s)]

FR = 0.10
SH = {m: nino(-A[m]["wf"][:, :, 0, :].astype(float)) for m in M}
RAW = {m: -A[m]["wf"][:, :, 0, :].astype(float) for m in M}
POS3 = ["centre", "strip_edge", "gap_centre"]

# event indices of each (layout, position), in the same seed order for every layout
IDX = {(c, p): np.where((E["case"] == c) & (E["position"] == p))[0] for c in ORDER for p in POS3 + ["uniform_x"]}
for p in POS3 + ["uniform_x"]:
    s0 = E["seed"][IDX[(ORDER[0], p)]]
    for c in ORDER: assert np.array_equal(E["seed"][IDX[(c, p)]], s0)
DRAW = {p: rng.integers(0, len(IDX[(ORDER[0], p)]), (B, len(IDX[(ORDER[0], p)]))) for p in POS3 + ["uniform_x"]}

out = {"B": B, "timing": {}, "shift": {}, "cluster": {}, "position": {}, "layout_pairs": {}}
BS = {}   # resampled values kept for layout comparisons

# ---------------------------------------------------------------- timing
for c in ORDER:
    cen = IDX[(c, "centre")]
    thr = {"raw": FR * np.median(RAW["elmer"][cen, 0].max(1)), "nino": FR * np.median(SH["elmer"][cen, 0].max(1))}
    ms_all = (E["meta"][:, nm.index("main_strip")] - 1).astype(int)
    for p in POS3:
        sel = IDX[(c, p)]; n = len(sel); r = {}
        # per-event hit-strip charge deficit of ParaPlate (paired), as in charge.json
        qE = -E["q"][sel, ms_all[sel], 0]; qP = -A["paraplate"]["q"][sel, ms_all[sel], 0]
        dq = 100 * (qP / qE - 1)
        for fe, S in (("raw", RAW), ("nino", SH)):
            T = {}; W = {}
            for m in M:
                lead, trail = crossings(S[m][sel, 0], thr[fe]); T[m] = lead
                W[m] = (trail - lead) if fe == "nino" else np.log(np.maximum(S[m][sel, 0].sum(1) * dt, 1e-6))
            OK = {m: ~np.isnan(T[m]) & ~np.isnan(W[m]) for m in M}
            def stats(ix):
                v = {}
                cfs = {}
                for m in M:
                    o = OK[m][ix]; t = T[m][ix][o]; w = W[m][ix][o]
                    v[f"{m}_sig"] = hw(t); v[f"{m}_sigwc"], cfs[m] = walk_sig(t, w); v[f"{m}_t50"] = np.median(t)
                for m in M[1:]:
                    both = OK[m][ix] & OK["elmer"][ix]
                    v[f"{m}_dsig"] = v[f"{m}_sig"] - v["elmer_sig"]; v[f"{m}_dsigwc"] = v[f"{m}_sigwc"] - v["elmer_sigwc"]
                    v[f"{m}_dt"] = np.median(T[m][ix][both] - T["elmer"][ix][both])
                    cfE = cfs["elmer"]
                    v[f"{m}_dt_wc"] = np.median((T[m][ix] - np.polyval(cfE, W[m][ix]))[both] - (T["elmer"][ix] - np.polyval(cfE, W["elmer"][ix]))[both])
                if fe == "nino":
                    v["pp_dq"] = np.median(dq[ix])
                return v
            v0 = stats(np.arange(n))
            bs = [stats(ix) for ix in DRAW[p]]
            for k in v0:
                s = np.array([b[k] for b in bs]); r[f"{fe}_{k}"] = summ(v0[k], s)
                BS[(c, p, fe, k)] = s
            for m in M: r[f"{fe}_{m}_eff"] = float(OK[m].mean())
        out["timing"][f"{c}|{p}"] = r
    print("timing done", c, flush=True)

# layout differences at the same track position (paired across layouts)
for p in POS3:
    for fe in ("raw", "nino"):
        for k in ("elmer_sig", "elmer_sigwc"):
            arr = np.array([BS[(c, p, fe, k)] for c in ORDER]); v = np.array([out["timing"][f"{c}|{p}"][f"{fe}_{k}"][0] for c in ORDER])
            mean_b = arr.mean(0)
            out["layout_pairs"][f"{p}|{fe}|{k}"] = {c: summ(v[i] - v.mean(), arr[i] - mean_b) for i, c in enumerate(ORDER)}

# ---------------------------------------------------------------- cluster size (fraction of >=2 strips above 5 % of the median centre charge)
for c in ORDER:
    N = LAY[c][0]; cen = IDX[(c, "centre")]
    ms = (E["meta"][cen, nm.index("main_strip")] - 1).astype(int)
    qref = np.median(-E["q"][cen, ms, 0])
    for p in ("strip_edge", "gap_centre"):
        sel = IDX[(c, p)]
        F = {m: ((-A[m]["q"][sel, :N, 0]) > 0.05 * qref).sum(1) >= 2 for m in M}
        r = {}
        for m in M:
            s = F[m][DRAW[p]].mean(1); r[m] = summ(F[m].mean(), s)
        for m in M[1:]:
            s = (F[m][DRAW[p]].astype(float) - F["elmer"][DRAW[p]]).mean(1); r[f"{m}_diff"] = summ((F[m].astype(float) - F["elmer"]).mean(), s)
        out["cluster"][f"{c}|{p}"] = r

# ---------------------------------------------------------------- position (uniform scan, as an_nino.py)
for c in ORDER:
    N, w, g = LAY[c]; pch = w + g; cen = IDX[(c, "centre")]
    thr_sh = FR * np.median(SH["elmer"][cen, 0].max(1)); qref = np.median(RAW["elmer"][cen, 0].sum(1) * dt)
    sel = IDX[(c, "uniform_x")]; x0 = E["meta"][sel, nm.index("x0")]
    ms = E["meta"][sel, nm.index("main_strip")].astype(int) - 1
    xcm = (ms - (N - 1) / 2) * pch; xs = np.stack([xcm, xcm - pch, xcm + pch], 1)
    valid = np.stack([np.ones(len(sel), bool), ms - 1 >= 0, ms + 1 <= N - 1], 1)
    RQ = {}; RT = {}; F2Q = {}; F2N = {}
    for m in M:
        q = RAW[m][sel].sum(2) * dt * valid; fq = q > 0.05 * qref; Qw = np.where(fq, q, 0)
        x_q = (Qw * xs).sum(1) / Qw.sum(1)
        S = SH[m][sel] * valid[:, :, None]; tot = np.zeros((len(sel), 3)); fired = np.zeros((len(sel), 3), bool)
        for k in range(3):
            lead, trail = crossings(S[:, k], thr_sh); fired[:, k] = ~np.isnan(lead); tot[:, k] = np.where(fired[:, k], trail - lead, 0)
        x_t = (tot * xs).sum(1) / np.maximum(tot.sum(1), 1e-12)
        okq = fq.any(1); okn = fired.any(1)
        RQ[m] = np.where(okq, (x_q - x0) ** 2, np.nan); RT[m] = np.where(okn, (x_t - x0) ** 2, np.nan)
        F2Q[m] = np.where(okq, fq.sum(1) >= 2, np.nan); F2N[m] = np.where(okn, fired.sum(1) >= 2, np.nan)
    D = DRAW["uniform_x"]; r = {"pitch_cm": pch}
    rms = lambda a, ix: 10 * np.sqrt(np.nanmean(a[ix], axis=-1))   # mm
    for m in M:
        r[m] = {"rms_q": summ(rms(RQ[m], slice(None)), rms(RQ[m], D)), "rms_tot": summ(rms(RT[m], slice(None)), rms(RT[m], D)),
                "f2_q": summ(np.nanmean(F2Q[m]), np.nanmean(F2Q[m][D], 1)), "f2_nino": summ(np.nanmean(F2N[m]), np.nanmean(F2N[m][D], 1))}
    for m in M[1:]:
        r[m]["ratio_q"] = summ(rms(RQ[m], slice(None)) / rms(RQ["elmer"], slice(None)), rms(RQ[m], D) / rms(RQ["elmer"], D))
        r[m]["ratio_tot"] = summ(rms(RT[m], slice(None)) / rms(RT["elmer"], slice(None)), rms(RT[m], D) / rms(RT["elmer"], D))
    out["position"][c] = r

json.dump(out, open("boot.json", "w"), indent=1)

# ---------------------------------------------------------------- printout
f = lambda a, s=1, d=2: f"{s*a[0]:.{d}f}±{s*a[1]:.{d}f}"
print("\nTIMING  sigma_t (ns), Elmer: raw / raw walk-corr / NINO / NINO ToT-corr")
for c in ORDER:
    for p in POS3:
        r = out["timing"][f"{c}|{p}"]
        print(f"{c} {p:11s}", f(r["raw_elmer_sig"]), f(r["raw_elmer_sigwc"]), f(r["nino_elmer_sig"]), f(r["nino_elmer_sigwc"]),
              "| NB dsigwc", f(r["nino_nebem2_dsigwc"], 1000, 0), "ps  dt", f(r["nino_nebem2_dt"], 1000, 0), "ps | PP dsigwc", f(r["nino_paraplate_dsigwc"], 1000, 0),
              "ps dt", f(r["nino_paraplate_dt"]), "dt_wc", f(r["nino_paraplate_dt_wc"]), "dq", f(r["nino_pp_dq"], 1, 1))
print("\nLAYOUT deviation from the six-layout mean, NINO ToT-corrected sigma (ps), paired")
for p in POS3:
    L = out["layout_pairs"][f"{p}|nino|elmer_sigwc"]; print(p, {c: f(L[c], 1000, 0) for c in ORDER})
print("LAYOUT deviation, raw uncorrected sigma (ps)")
for p in POS3:
    L = out["layout_pairs"][f"{p}|raw|elmer_sig"]; print(p, {c: f(L[c], 1000, 0) for c in ORDER})
print("\nCLUSTER f2 at 5 %: E / N / P  ; P-E")
for c in ORDER:
    print(c, " | ".join(f"{p[:5]} " + "/".join(f(out['cluster'][f'{c}|{p}'][m]) for m in M) + "  d " + f(out['cluster'][f'{c}|{p}']['paraplate_diff']) for p in ("strip_edge", "gap_centre")))
print("\nPOSITION rms (mm) unshaped / NINO ; ratio N, P (unshaped, NINO); f2 q/nino Elmer")
for c in ORDER:
    r = out["position"][c]
    print(c, " | ".join(f"{NAME[m]} {f(r[m]['rms_q'])}/{f(r[m]['rms_tot'])}" for m in M),
          "| N", f(r["nebem2"]["ratio_q"]), f(r["nebem2"]["ratio_tot"]), "| P", f(r["paraplate"]["ratio_q"]), f(r["paraplate"]["ratio_tot"]),
          "| f2", f(r["elmer"]["f2_q"]), f(r["elmer"]["f2_nino"]))
