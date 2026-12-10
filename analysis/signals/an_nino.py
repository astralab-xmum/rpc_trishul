"""NINO-like front end versus the unshaped induced current: timing and position for all solvers.

NINO model (Anghinolfi et al., NIM A 533 (2004) 183; IEEE TNS 51 (2004) 1974):
  amplifier with 1 ns peaking time -> unipolar CR-RC^2 response h(t)=(t/tau)^2 exp(-t/tau), tau=0.5 ns,
  normalised so that an instantaneous charge Q gives a peak amplitude Q (fC-equivalent);
  leading-edge discriminator; output width = time over threshold (ToT), used for slewing correction
  and as charge estimate.  Noise-free.  The threshold is set relative to the simulated signal
  (fraction of the median amplitude of central-strip hits at the strip centre), because the prompt
  charges of this simulation (median ~2 fC, no space charge) are below NINO's 10-100 fC range.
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

A = load(); E = A["elmer"]; nm = E["names"]; tg = E["tg"]; dt = tg[1] - tg[0]
TAU = 0.5
tt = np.arange(0, 15 * TAU, dt); h = (tt / TAU) ** 2 * np.exp(-tt / TAU)
h = h / (h.max() / dt) / 1.0   # delta charge Q (current Q/dt in one bin) -> peak Q
def nino(I):  # I: (..., nt) current in fC/ns
    return fftconvolve(I, h[(None,) * (I.ndim - 1)], axes=-1)[..., :I.shape[-1]]

def crossings(S, thr):
    """leading and trailing crossing of thr (scalar or per-row) by linear interpolation"""
    thr = np.broadcast_to(np.asarray(thr, float).reshape(-1, 1) if np.ndim(thr) else thr, (S.shape[0], 1))
    ab = S >= thr
    n = S.shape[1]
    lead = np.full(S.shape[0], np.nan); trail = np.full(S.shape[0], np.nan)
    has = ab.any(1)
    i = np.argmax(ab, 1)
    j = n - 1 - np.argmax(ab[:, ::-1], 1)
    for k in np.where(has)[0]:
        a = i[k]
        if a > 0:
            y0, y1 = S[k, a - 1], S[k, a]; lead[k] = tg[a - 1] + (thr[k, 0] - y0) / (y1 - y0) * dt
        b = j[k]
        if b < n - 1:
            y0, y1 = S[k, b], S[k, b + 1]; trail[k] = tg[b] + (thr[k, 0] - y0) / (y1 - y0) * dt
    return lead, trail

def half_width(x):
    a, b = np.quantile(x, [.16, .84]); return float((b - a) / 2)

FR = 0.10            # threshold: 10 % of the median central-strip amplitude at the strip centre
res = {"timing": {}, "position": {}}
SHm = {m: nino(-A[m]["wf"][:, :, 0, :].astype(float)) for m in M}     # (N,3,nt): main,left,right
RAWm = {m: -A[m]["wf"][:, :, 0, :].astype(float) for m in M}

# ---------------- timing (main strip) ----------------
for c in ORDER:
    cen = np.where((E["case"] == c) & (E["position"] == "centre"))[0]
    thr_sh = FR * np.median(SHm["elmer"][cen, 0].max(1))
    thr_raw = FR * np.median(RAWm["elmer"][cen, 0].max(1))
    for p in ["centre", "strip_edge", "gap_centre"]:
        sel = np.where((E["case"] == c) & (E["position"] == p))[0]
        r = {}
        for fe, S, thr in (("raw", RAWm, thr_raw), ("nino", SHm, thr_sh)):
            T = {}; W = {}
            for m in M:
                lead, trail = crossings(S[m][sel, 0], np.full(len(sel), thr))
                T[m] = lead
                if fe == "nino": W[m] = trail - lead                      # ToT
                else: W[m] = np.log(np.maximum(S[m][sel, 0].sum(1) * dt, 1e-6))  # log charge
            for m in M:
                ok = ~np.isnan(T[m]) & ~np.isnan(W[m])
                t = T[m][ok]; w = W[m][ok]
                cf = np.polyfit(w, t, 2) if ok.sum() > 20 else None
                if m == "elmer": cfE = cf
                rr = t - np.polyval(cf, w)
                r[f"{fe}_{m}_eff"] = float(ok.mean()); r[f"{fe}_{m}_sig"] = half_width(t); r[f"{fe}_{m}_sigwc"] = half_width(rr)
                r[f"{fe}_{m}_t50"] = float(np.median(t))
                if m != "elmer":
                    both = ok & ~np.isnan(T["elmer"])
                    r[f"{fe}_{m}_dt"] = float(np.median(T[m][both] - T["elmer"][both]))
                    # shift after the Elmer slewing correction is applied to the solver's own ToT/charge
                    okE = ~np.isnan(T["elmer"]) & ~np.isnan(W["elmer"])
                    both2 = ok & okE
                    r[f"{fe}_{m}_dt_wc"] = float(np.median((T[m] - np.polyval(cfE, W[m]))[both2] - (T["elmer"] - np.polyval(cfE, W["elmer"]))[both2]))
        res["timing"][f"{c}|{p}"] = r

# ---------------- position (uniform scan) ----------------
for c in ORDER:
    N, w, g = LAY[c]; pch = w + g
    cen = np.where((E["case"] == c) & (E["position"] == "centre"))[0]
    thr_sh = FR * np.median(SHm["elmer"][cen, 0].max(1))
    qref = np.median(RAWm["elmer"][cen, 0].sum(1) * dt)
    sel = np.where((E["case"] == c) & (E["position"] == "uniform_x"))[0]
    x0 = E["meta"][sel, nm.index("x0")]
    ms = E["meta"][sel, nm.index("main_strip")].astype(int) - 1
    xc_main = (ms - (N - 1) / 2) * pch
    xs = np.stack([xc_main, xc_main - pch, xc_main + pch], 1)
    valid = np.stack([np.ones(len(sel), bool), ms - 1 >= 0, ms + 1 <= N - 1], 1)
    r = {"pitch_cm": pch}
    for m in M:
        q = RAWm[m][sel].sum(2) * dt * valid                # induced charge, 3 strips
        fired_q = q > 0.05 * qref
        Qw = np.where(fired_q, q, 0)
        x_q = (Qw * xs).sum(1) / Qw.sum(1)
        S = SHm[m][sel] * valid[:, :, None]
        tot = np.zeros((len(sel), 3)); fired = np.zeros((len(sel), 3), bool)
        for k in range(3):
            lead, trail = crossings(S[:, k], np.full(len(sel), thr_sh))
            fired[:, k] = ~np.isnan(lead); tot[:, k] = np.where(fired[:, k], trail - lead, 0)
        x_tot = (tot * xs).sum(1) / np.maximum(tot.sum(1), 1e-12)
        x_dig = (fired * xs).sum(1) / np.maximum(fired.sum(1), 1)
        okq = fired_q.any(1); okn = fired.any(1)
        rec = {"x0": x0.tolist(), "x_q": x_q.tolist(), "x_tot": x_tot.tolist(), "n_q": fired_q.sum(1).tolist(), "n_nino": fired.sum(1).tolist()}
        r[m] = {"rms_q": float(np.sqrt(np.mean((x_q[okq] - x0[okq]) ** 2))),
                "rms_tot": float(np.sqrt(np.mean((x_tot[okn] - x0[okn]) ** 2))),
                "rms_dig": float(np.sqrt(np.mean((x_dig[okn] - x0[okn]) ** 2))),
                "eff_q": float(okq.mean()), "eff_nino": float(okn.mean()),
                "f2_q": float((fired_q.sum(1)[okq] >= 2).mean()), "f2_nino": float((fired.sum(1)[okn] >= 2).mean()),
                "rec": rec}
    res["position"][c] = r

json.dump(res, open("nino.json", "w"))
print("thr fraction", FR)
print("TIMING sigma (ns): raw LE [walk-corr]  |  NINO LE [ToT-corr]   ; PP shift raw/NINO (ns) ; neBEM shift NINO (ps)")
for k, r in res["timing"].items():
    print(f"{k:22s} raw {r['raw_elmer_sig']:.2f} [{r['raw_elmer_sigwc']:.2f}] eff {r['raw_elmer_eff']:.2f} | NINO {r['nino_elmer_sig']:.2f} [{r['nino_elmer_sigwc']:.2f}] eff {r['nino_elmer_eff']:.2f} | PP {r['raw_paraplate_dt']:+.2f}/{r['nino_paraplate_dt']:+.2f} wc {r['nino_paraplate_dt_wc']:+.2f} | NB {1000*r['nino_nebem2_dt']:+.0f} | sigPP-E nino {r['nino_paraplate_sigwc']-r['nino_elmer_sigwc']:+.3f} sigNB-E {r['nino_nebem2_sigwc']-r['nino_elmer_sigwc']:+.3f}")
print("POSITION rms (mm): charge centroid / NINO ToT centroid / NINO digital ; f2 q/nino")
for c in ORDER:
    r = res["position"][c]
    print(c, f"p/sqrt12={10*r['pitch_cm']/np.sqrt(12):.2f}", " | ".join(f"{NAME[m]} {10*r[m]['rms_q']:.2f}/{10*r[m]['rms_tot']:.2f}/{10*r[m]['rms_dig']:.2f} f2 {r[m]['f2_q']:.2f}/{r[m]['f2_nino']:.2f} eff {r[m]['eff_nino']:.2f}" for m in M))
