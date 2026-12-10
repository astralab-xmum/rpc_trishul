#!/usr/bin/env python3
"""Event-level comparison of the step3 signals of Elmer, neBEM and ParaPlate.

    python3 signals/compare_events.py --root . --ids V01 V04 --positions centre gap_centre ... \
        [--drift elmer] [--plane top] [--threshold 0.10] [--qthr 0] [--ref Elmer]

For every event folder (cases/<method>/case_<ID>/signals/<position>/{paired,stat}/<event>/; with --drift own
signals_drift-own/<position>/...) it reads
status.txt, primaries.txt and the strip files mip_signal_hybrid_ions_<Top|Bottom>Strip<k>.dat
(columns: time [ns], I_total, I_electron, I_ion [fC/ns]) and computes per event:

  Qe_k, Qion_k, Qtot_k   charge of strip k (integral of the electron / ion / total current) [fC]
  hit strip              strip with the largest prompt charge |Qe_k|; its sign sets the polarity
  share_k                Qe_k / sum_j Qe_j (polarity-aligned); cluster size = #strips with share >= --threshold
  centroid, bias         sum c_k Qe_k / sum Qe_k over strips with positive aligned charge; bias = centroid - x0
  waveform (hit strip)   peak |I_e|, t_peak, t10, rise 10-90 %, FWHM, charge-weighted mean time
  detected               ok and |Qe_hit| >= --qthr [fC]

paired events (same seed in every method): differences method - reference event by event, mean +- SEM of
  the difference, paired significance, primaries check (md5 of primaries.txt must match), and events where
  the hit strip / cluster size changes.
stat events (no seed fixed): mean +- SEM and spread per method, Welch t-test and two-sample KS test against
  the reference, efficiency (detected / attempted) with binomial error, failure reasons.

Output: results/compare/signals/  events_<ID>_<position>.csv, paired_<ID>_<position>.csv,
        stat_<ID>_<position>.csv, plots/<ID>_<position>.png, signals.md (overview of everything).
"""
import argparse, csv, glob, hashlib, math, os, re, sys, warnings
warnings.filterwarnings("ignore")
from collections import Counter, defaultdict
import numpy as np

# NEBEM_SIG_DIR=nebem2 compares the aligned neBEM study (cases/nebem2) instead of cases/nebem
NEBEM_DIR = os.environ.get("NEBEM_SIG_DIR", "nebem")
METHODS = (("elmer", "Elmer"), (NEBEM_DIR, "neBEM"), ("paraplate", "ParaPlate"))
COL = {"Elmer": "#EB6834", "neBEM": "#2A78D6", "ParaPlate": "#3A9E6F"}
PROPS = ["n_primaries", "Qe_hit [fC]", "Qe_sum [fC]", "Qion_hit [fC]", "Qtot_hit [fC]", "share_hit", "share_neighbour_max",
         "cluster_size", "centroid_bias [cm]", "peak_Ie_hit [fC/ns]", "t_peak [ns]", "t10 [ns]", "rise_10_90 [ns]",
         "FWHM [ns]", "<t>_Q [ns]"]
KEYPROPS = ["Qe_hit [fC]", "Qe_sum [fC]", "share_hit", "cluster_size", "centroid_bias [cm]", "peak_Ie_hit [fC/ns]", "t_peak [ns]", "rise_10_90 [ns]"]
trapz = getattr(np, "trapezoid", None) or np.trapz


def geom(case_dir):
    t = open(os.path.join(case_dir, "RPCGeom.hh")).read()
    g = lambda k: float(re.search(rf"{k}\s*=\s*([0-9.eE+-]+)", t).group(1))
    return int(g("nStrips")), g("stripWidth"), g("stripGap")


def read_status(fn):
    s = open(fn).read().split()
    d = {"state": s[0]}
    for tok in s[1:]:
        if "=" in tok:
            k, v = tok.split("=", 1); d[k] = v
    d["reason"] = open(fn).read().split("reason=", 1)[1].strip() if "reason=" in open(fn).read() else ""
    return d


def wf_metrics(t, a):
    """a: polarity-aligned current (positive pulse)."""
    if len(a) < 3 or a.max() <= 0:
        return dict.fromkeys(["peak_Ie_hit [fC/ns]", "t_peak [ns]", "t10 [ns]", "rise_10_90 [ns]", "FWHM [ns]", "<t>_Q [ns]"], float("nan"))
    ip = int(np.argmax(a)); pk = a[ip]

    def cross(frac, rising=True):
        thr = frac * pk
        rng = range(0, ip) if rising else range(ip, len(a) - 1)
        for k in rng:
            if rising and a[k] < thr <= a[k + 1]:
                return t[k] + (t[k + 1] - t[k]) * (thr - a[k]) / (a[k + 1] - a[k])
            if not rising and a[k] >= thr > a[k + 1]:
                return t[k] + (t[k + 1] - t[k]) * (a[k] - thr) / (a[k] - a[k + 1])
        return float("nan")
    t10, t90, r50, f50 = cross(0.1), cross(0.9), cross(0.5), cross(0.5, False)
    ap = np.clip(a, 0, None)
    return {"peak_Ie_hit [fC/ns]": float(pk), "t_peak [ns]": float(t[ip]), "t10 [ns]": t10, "rise_10_90 [ns]": t90 - t10,
            "FWHM [ns]": f50 - r50, "<t>_Q [ns]": float(trapz(t * ap, t) / trapz(ap, t)) if trapz(ap, t) > 0 else float("nan")}


def event_props(ev, n, pitch, x0, plane, thr, qthr):
    """Properties of one event folder; None for waveforms if the event failed."""
    st = read_status(os.path.join(ev, "status.txt"))
    r = {"event": os.path.basename(ev), "seed": st.get("seed", "-"), "ok": st["state"] == "ok", "reason": st.get("reason", "")}
    pf = os.path.join(ev, "primaries.txt")
    if os.path.exists(pf):
        b = open(pf, "rb").read()
        r["primaries_md5"] = hashlib.md5(b).hexdigest()[:12]
        r["n_primaries"] = sum(1 for l in b.decode().splitlines() if l and not l.startswith("#"))
    else:
        r["primaries_md5"] = "missing"; r["n_primaries"] = float("nan")
    if not r["ok"]:
        r["detected"] = False
        return r, None
    lab = "TopStrip" if plane in ("top", "both") else "BottomStrip"
    T, Ie, Qe, Qi, Qt = None, [], [], [], []
    for k in range(1, n + 1):
        f = os.path.join(ev, f"mip_signal_hybrid_ions_{lab}{k}.dat")
        if not os.path.exists(f):
            r["ok"] = False; r["reason"] = f"missing {os.path.basename(f)}"; r["detected"] = False
            return r, None
        d = np.loadtxt(f, comments="#", ndmin=2)
        t = d[:, 0]; T = t if T is None else T
        Ie.append(d[:, 2]); Qe.append(trapz(d[:, 2], t)); Qi.append(trapz(d[:, 3], t)); Qt.append(trapz(d[:, 1], t))
    Qe, Qi, Qt = map(np.array, (Qe, Qi, Qt))
    h = int(np.argmax(np.abs(Qe))); s = 1.0 if Qe[h] >= 0 else -1.0
    q = s * Qe; qsum = q.sum()
    share = q / qsum if qsum != 0 else np.full(n, np.nan)
    c = (np.arange(1, n + 1) - (n + 1) / 2) * pitch
    qp = np.clip(q, 0, None)
    nb = [share[j] for j in (h - 1, h + 1) if 0 <= j < n]
    r.update({"hit_strip": h + 1, "Qe_hit [fC]": abs(Qe[h]), "Qe_sum [fC]": qsum, "Qion_hit [fC]": s * Qi[h], "Qtot_hit [fC]": s * Qt[h],
              "share_hit": share[h], "share_neighbour_max": max(nb) if nb else 0.0,
              "cluster_size": int(np.sum(share >= thr)), "centroid_bias [cm]": float((c * qp).sum() / qp.sum() - x0) if qp.sum() > 0 else float("nan")})
    for k in range(n):
        r[f"Qe_{k + 1} [fC]"] = s * Qe[k]
    r.update(wf_metrics(T, s * Ie[h]))
    r["detected"] = abs(Qe[h]) >= qthr
    return r, (T, s * Ie[h])


# ------------------------------------------------------------------ statistics without scipy
def welch(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if len(a) < 2 or len(b) < 2:
        return float("nan"), float("nan")
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    if va + vb == 0:
        return 0.0, 1.0
    t = (a.mean() - b.mean()) / math.sqrt(va + vb)
    try:
        from scipy import stats
        dof = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
        return t, float(2 * stats.t.sf(abs(t), dof))
    except Exception:
        return t, math.erfc(abs(t) / math.sqrt(2))


def ks2(a, b):
    a, b = np.sort(np.asarray(a, float)), np.sort(np.asarray(b, float))
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if len(a) < 2 or len(b) < 2:
        return float("nan"), float("nan")
    try:
        from scipy import stats
        r = stats.ks_2samp(a, b); return float(r.statistic), float(r.pvalue)
    except Exception:
        x = np.concatenate([a, b])
        D = float(np.max(np.abs(np.searchsorted(a, x, "right") / len(a) - np.searchsorted(b, x, "right") / len(b))))
        ne = len(a) * len(b) / (len(a) + len(b)); lam = (math.sqrt(ne) + 0.12 + 0.11 / math.sqrt(ne)) * D
        p = 2 * sum((-1) ** (j - 1) * math.exp(-2 * j * j * lam * lam) for j in range(1, 101))
        return D, min(max(p, 0.0), 1.0)


def mean_sem(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    if len(v) == 0:
        return float("nan"), float("nan"), float("nan"), 0
    return float(v.mean()), float(v.std(ddof=1) / math.sqrt(len(v))) if len(v) > 1 else float("nan"), float(v.std(ddof=1)) if len(v) > 1 else float("nan"), len(v)


def mean_wave(waves, tref):
    if not waves:
        return None
    W = np.array([np.interp(tref, t, a, left=0, right=0) for t, a in waves])
    return W.mean(0), W.std(0, ddof=1) / math.sqrt(len(W)) if len(W) > 1 else np.zeros(len(tref))


def fmt(x, n=4):
    return "-" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:.{n}g}"


def plot_case(plt, args):
    cid, pos, have, ev_by, pr, ref, a, out = args
    fig, ax = plt.subplots(2, 3, figsize=(15, 7.6))

    for pre in have:
        for mode, ls in (("stat", "-"), ("paired", "--")):
            W = [wv for p, wv in ev_by[pre].get(mode, []) if wv is not None]
            if W:
                tref = W[0][0]; mw = mean_wave(W, tref)
                ax[0, 0].plot(tref, mw[0], color=COL[pre], ls=ls, label=f"{pre} {mode} (n={len(W)})")
                ax[0, 0].fill_between(tref, mw[0] - mw[1], mw[0] + mw[1], color=COL[pre], alpha=0.15, lw=0)
        for j, (k, a_) in enumerate((("Qe_hit [fC]", ax[0, 2]), ("cluster_size", ax[1, 0]), ("centroid_bias [cm]", ax[1, 1]), ("t_peak [ns]", ax[1, 2]))):
            v = np.array([p.get(k, np.nan) for p, _ in ev_by[pre].get("stat", []) + ev_by[pre].get("paired", []) if p["ok"]], float)
            v = v[np.isfinite(v)]
            if len(v) == 0:
                continue
            if k == "cluster_size":
                u, c_ = np.unique(v, return_counts=True)
                off = {"Elmer": -0.25, "neBEM": 0, "ParaPlate": 0.25}[pre]
                a_.bar(u + off, c_ / c_.sum(), width=0.24, color=COL[pre], label=pre)
            else:
                if k == "Qe_hit [fC]":
                    v = np.log10(np.clip(v, 1e-6, None))
                lo, hi = float(v.min()), float(v.max())
                if hi - lo <= 1e-9 * max(1.0, abs(lo)):       # all events equal (e.g. no spread at all)
                    a_.axvline(lo, color=COL[pre], lw=1.5, label=f"{pre} (n={len(v)}, all = {lo:.4g})")
                else:
                    a_.hist(v, bins=min(30, max(5, len(np.unique(v)))), range=(lo, hi), histtype="step", density=True,
                            color=COL[pre], lw=1.5, label=f"{pre} (n={len(v)})")
    if ref in pr:
        for pre in have:
            if pre == ref or not pr.get(pre):
                continue
            S = [s for s in pr[ref] if s in pr[pre] and pr[ref][s][0]["ok"] and pr[pre][s][0]["ok"]]
            if S:
                e = np.array([pr[ref][s][0]["Qe_hit [fC]"] for s in S]); v = np.array([pr[pre][s][0]["Qe_hit [fC]"] for s in S])
                ax[0, 1].loglog(e, v, "o", ms=4, color=COL[pre], mfc="none", label=f"{pre} (n={len(S)})")
        lim = ax[0, 1].get_xlim(); ax[0, 1].plot(lim, lim, color="#8A8984", lw=0.8)
    titles = [("mean prompt current, hit strip (band: ±SEM)", "t [ns]"), (f"paired: Qe_hit vs {ref} [fC]", f"{ref} Qe_hit [fC]"),
              ("log10 Qe_hit [fC] (all ok events)", "log10 Qe_hit"), ("cluster size", "strips"),
              ("centroid - x0 [cm]", "cm"), ("t_peak, hit strip [ns]", "ns")]
    for a_, (tt, xl) in zip(ax.flat, titles):
        a_.set_title(tt, loc="left", fontsize=9.5); a_.set_xlabel(xl)
        if a_.get_legend_handles_labels()[0]:
            a_.legend(fontsize=7.5)
    fig.suptitle(f"{cid}, {pos} (drift: {a.drift})", fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(out, "plots", f"{cid}_{pos}.png")); plt.close(fig)


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=".")
    ap.add_argument("--ids", nargs="+", required=True)
    ap.add_argument("--positions", nargs="+", required=True)
    ap.add_argument("--drift", default=os.environ.get("SIG_DRIFT", "elmer"))
    ap.add_argument("--plane", default="top")
    ap.add_argument("--threshold", type=float, default=0.10)
    ap.add_argument("--qthr", type=float, default=0.0)
    ap.add_argument("--ref", default="Elmer")
    ap.add_argument("--use-stat", choices=("no", "yes"), default="no",
                    help="also use the statistical events (no fixed seed); default no: the paired events only. "
                         "The stat event folders are never deleted, only left out of the comparison.")
    a = ap.parse_args()
    R = a.root
    out = os.path.join(R, "results", "compare", "signals" + ("" if NEBEM_DIR == "nebem" else "_" + NEBEM_DIR)); os.makedirs(os.path.join(out, "plots"), exist_ok=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                         "grid.color": "#E5E4E0", "legend.frameon": False, "savefig.dpi": 140})

    MD = [f"# Induced signals: {' / '.join(p for _, p in METHODS)} (drift field: {a.drift}, read-out plane: {a.plane})", "",
          f"Cluster size: strips with prompt-charge share >= {a.threshold:.0%}. Detected: |Qe_hit| >= {a.qthr} fC.",
          "paired = same seed in every method (differences are event by event); stat = no seed fixed (independent samples).",
          f"Statistical events used: {a.use_stat} (SIG_USE_STAT).", ""]
    overview = []
    for cid in a.ids:
        for pos in a.positions:
            ev_by = {}        # method -> mode -> list of (props, wave)
            for m, pre in METHODS:
                cd = os.path.join(R, "cases", m, f"case_{cid}")
                # layout: signals/<pos> (SIG_DRIFT=elmer), signals_drift-own/<pos>; older layout: signals/<drift>/<pos>
                cands = [os.path.join(cd, "signals" if a.drift == "elmer" else f"signals_drift-{a.drift}", pos),
                         os.path.join(cd, "signals", a.drift, pos)]
                base = next((c for c in cands if os.path.isdir(os.path.join(c, "paired")) or os.path.isdir(os.path.join(c, "stat"))), cands[0])
                if not os.path.isdir(base) or not os.path.exists(os.path.join(cd, "RPCGeom.hh")):
                    continue
                n, w, g = geom(cd); pitch = w + g
                x0 = {"centre": 0, "strip_edge": w / 2, "gap_centre": w / 2 + g / 2, "next_centre": pitch,
                      "outer_centre": (n - 1) / 2 * pitch, "near_boundary": 4.15, "strip_end": 0,
                      "spacer_edge": 0, "spacer_near": 0}[pos]
                for mode in (("paired", "stat", "repeat") if a.use_stat == "yes" else ("paired", "repeat")):
                    evs = sorted(glob.glob(os.path.join(base, mode, "*", "status.txt")))
                    if evs:
                        ev_by.setdefault(pre, {})[mode] = [event_props(os.path.dirname(f), n, pitch, x0, a.plane, a.threshold, a.qthr) for f in evs]
            if not ev_by:
                continue
            have = sorted(ev_by, key=[p for _, p in METHODS].index)
            tag = f"{cid}_{pos}"
            ref = a.ref if a.ref in ev_by else have[0]
            # ---- event table
            rows = []
            for pre in have:
                for mode, L in ev_by[pre].items():
                    for p, _ in L:
                        rows.append({"method": pre, "mode": mode, **p})
            keys = list(dict.fromkeys(k for r in rows for k in r))
            with open(os.path.join(out, f"events_{tag}.csv"), "w", newline="") as fh:
                wr = csv.DictWriter(fh, fieldnames=keys); wr.writeheader(); wr.writerows(rows)
            MD += [f"## {cid}, {pos}", ""]
            cnt = ", ".join(f"{pre}: " + " ".join(f"{mode} {sum(p['ok'] for p, _ in L)}/{len(L)} ok" for mode, L in ev_by[pre].items()) for pre in have)
            MD += [f"Events: {cnt}", ""]
            fails = Counter((pre, p["reason"]) for pre in have for L in ev_by[pre].values() for p, _ in L if not p["ok"])
            if fails:
                MD += ["Failed events (reason from status.txt):", ""] + [f"- {pre}: {n_}× {why}" for (pre, why), n_ in fails.most_common(8)] + [""]
            ov = {"case": cid, "position": pos}

            # ---- reproducibility: same method, same seed, run twice
            rep_lines = []
            for pre in have:
                R2 = {p["seed"]: p for p, _ in ev_by[pre].get("repeat", []) if p["ok"]}
                R1 = {p["seed"]: p for p, _ in ev_by[pre].get("paired", []) if p["ok"]}
                common = [s_ for s_ in R2 if s_ in R1]
                if common:
                    rr_ = np.array([R2[s_]["Qe_sum [fC]"] / R1[s_]["Qe_sum [fC]"] for s_ in common])
                    ident = int(np.sum(np.abs(rr_ - 1) < 1e-9)); close = int(np.sum(np.abs(rr_ - 1) < 0.01))
                    samep = sum(R2[s_]["primaries_md5"] == R1[s_]["primaries_md5"] for s_ in common)
                    rep_lines.append(f"- {pre}: {len(common)} seeds run twice: primaries identical {samep}, Qe_sum identical {ident}, "
                                     f"within 1 % {close}, max |ratio-1| {100 * np.max(np.abs(rr_ - 1)):.3g} %")
                    ov[f"repeat {pre} identical"] = f"{ident}/{len(common)}"
            if rep_lines:
                MD += ["### Reproducibility (same method, same seed, two runs)", ""] + rep_lines + [
                    "", "If these are not all identical, step3 is not reproducible by itself, and 'diverged' pairs between methods are expected at the same rate.", ""]

            # ---- paired comparison
            prow = []
            pr = {pre: {p["seed"]: (p, wv) for p, wv in ev_by[pre].get("paired", [])} for pre in have}
            if ref in pr and pr[ref]:
                MD += [f"### Paired events (same seed), reference {ref}", ""]
                for pre in have:
                    if pre == ref or not pr.get(pre):
                        continue
                    seeds = sorted(set(pr[ref]) & set(pr[pre]), key=lambda s: int(s) if s.isdigit() else 0)
                    both_ok = [s for s in seeds if pr[ref][s][0]["ok"] and pr[pre][s][0]["ok"]]
                    with_prim = [s for s in seeds if "missing" not in (pr[ref][s][0]["primaries_md5"], pr[pre][s][0]["primaries_md5"])]
                    same_prim = [s for s in with_prim if pr[ref][s][0]["primaries_md5"] == pr[pre][s][0]["primaries_md5"]]
                    okdiff = [s for s in seeds if pr[ref][s][0]["ok"] != pr[pre][s][0]["ok"]]
                    hitdiff = sum(pr[ref][s][0]["hit_strip"] != pr[pre][s][0]["hit_strip"] for s in both_ok)
                    cldiff = sum(pr[ref][s][0]["cluster_size"] != pr[pre][s][0]["cluster_size"] for s in both_ok)
                    MD += [f"**{pre} vs {ref}:** {len(seeds)} common seeds, primaries identical in {len(same_prim)}/{len(with_prim)}"
                           + ("" if len(same_prim) == len(with_prim) else "  ⚠ PAIRING BROKEN: same seed, different primaries (run ./run.sh signals seedtest)")
                           + f"; both ok {len(both_ok)}; ok in only one method {len(okdiff)}; hit strip differs {hitdiff}; cluster size differs {cldiff}.", ""]
                    use = [s for s in both_ok if s in same_prim] or both_ok
                    # Same seed + same drift map should give the same avalanche, so Qe_sum(method)/Qe_sum(ref) is the
                    # same number for every pair (the weighting-field effect). Pairs more than 1 % away from the median
                    # ratio had a different avalanche ("diverged"); the median over the other pairs is the clean result.
                    rs = np.array([pr[pre][s][0]["Qe_sum [fC]"] / pr[ref][s][0]["Qe_sum [fC]"] if pr[ref][s][0]["Qe_sum [fC]"] else np.nan for s in use])
                    medr = np.nanmedian(rs) if len(rs) else np.nan
                    same_av = [s for s, r_ in zip(use, rs) if np.isfinite(r_) and abs(r_ / medr - 1) <= 0.01]
                    MD += [f"Same avalanche (Qe_sum ratio within 1 % of the median): {len(same_av)}/{len(use)} pairs; "
                           f"diverged: {len(use) - len(same_av)}.", ""]
                    MD += [f"| property | {ref} mean | {pre} mean | mean diff ± SEM | rel [%] | diff/SEM | r | median rel [%], same-avalanche pairs (IQR) |",
                           "|---|---|---|---|---|---|---|---|"]
                    for k in PROPS[1:]:
                        e = np.array([pr[ref][s][0].get(k, np.nan) for s in use], float)
                        v = np.array([pr[pre][s][0].get(k, np.nan) for s in use], float)
                        ok_ = np.isfinite(e) & np.isfinite(v)
                        if ok_.sum() < 1:
                            continue
                        d = v[ok_] - e[ok_]; md, sd, _, nn = mean_sem(d)
                        rel = 100 * md / abs(e[ok_].mean()) if abs(e[ok_].mean()) > 1e-12 else float("nan")
                        rr = float(np.corrcoef(e[ok_], v[ok_])[0, 1]) if ok_.sum() > 2 and e[ok_].std() > 0 and v[ok_].std() > 0 else float("nan")
                        z = md / sd if sd and np.isfinite(sd) and sd > 0 else float("nan")
                        prow.append({"case": cid, "position": pos, "method": pre, "ref": ref, "property": k, "n_pairs": nn,
                                     "ref_mean": e[ok_].mean(), "method_mean": v[ok_].mean(), "mean_diff": md, "sem_diff": sd,
                                     "rel_diff_%": rel, "diff/SEM": z, "pearson_r": rr, "primaries_identical": len(same_prim), "primaries_compared": len(with_prim), "common_seeds": len(seeds)})
                        ee = np.array([pr[ref][s][0].get(k, np.nan) for s in same_av], float)
                        vv = np.array([pr[pre][s][0].get(k, np.nan) for s in same_av], float)
                        okk = np.isfinite(ee) & np.isfinite(vv) & (np.abs(ee) > 1e-12)
                        if okk.sum() and k not in ("cluster_size", "n_primaries"):
                            q = 100 * (vv[okk] - ee[okk]) / np.abs(ee[okk])
                            mrel, q1, q3 = float(np.median(q)), float(np.percentile(q, 25)), float(np.percentile(q, 75))
                        else:
                            mrel = q1 = q3 = float("nan")
                        prow[-1].update({"same_avalanche_pairs": len(same_av), "median_rel_%_same_avalanche": mrel, "q25": q1, "q75": q3})
                        MD.append(f"| {k} | {fmt(e[ok_].mean())} | {fmt(v[ok_].mean())} | {fmt(md, 3)} ± {fmt(sd, 2)} | {fmt(rel, 3)} | {fmt(z, 3)} | {fmt(rr, 3)} | "
                                  f"{fmt(mrel, 3)} ({fmt(q1, 3)} .. {fmt(q3, 3)}) |")
                        if k == "Qe_hit [fC]":
                            ov[f"paired {pre} prim. identical"] = f"{len(same_prim)}/{len(with_prim)}"
                            ov[f"paired {pre} same avalanche"] = f"{len(same_av)}/{len(use)}"
                            ov[f"paired {pre} Qe_hit median rel%"] = mrel
                        if k == "Qe_sum [fC]":
                            ov[f"paired {pre} Qe_sum median rel%"] = mrel
                        if k == "cluster_size":
                            ov[f"paired {pre} Δcluster"] = md
                    MD.append("")
                if prow:
                    with open(os.path.join(out, f"paired_{tag}.csv"), "w", newline="") as fh:
                        wr = csv.DictWriter(fh, fieldnames=list(prow[0])); wr.writeheader(); wr.writerows(prow)

            # ---- statistical comparison
            srow = []
            st = {pre: [p for p, _ in ev_by[pre].get("stat", [])] for pre in have}
            from_paired = not any(st.values())
            if from_paired:
                # every paired event is an independent MIP event, so each method's paired set is also a valid sample
                # of its own distribution. The samples of different methods are correlated (same seeds), so
                # Welch/KS between methods do not apply: the paired table above is the test.
                st = {pre: [p for p, _ in ev_by[pre].get("paired", [])] for pre in have}
            if any(st.values()):
                MD += ["### Distributions per method " + ("(from the paired events; between-method tests: see paired table)" if from_paired
                                                         else "(statistical events, no seed fixed)"), ""]
                tcols = [] if from_paired else [pre for pre in have if st[pre] and pre != ref and st.get(ref)]
                hdr = "| property | " + " | ".join(f"{pre} mean ± SEM (σ)" for pre in have if st[pre]) + " |" + \
                      "".join(f" {pre}: Welch p / KS p |" for pre in tcols)
                MD += [hdr, "|---|" + "---|" * (hdr.count("|") - 2)]
                eff = {}
                for pre in have:
                    L = st[pre]
                    # set-up failures (grid self-test, map check) say nothing about the detector: not counted
                    L = [p for p in L if not any(x in p.get("reason", "") for x in ("SELF-TEST", "mismatch"))]
                    if L:
                        k_ = sum(p["detected"] for p in L); n_ = len(L); e_ = k_ / n_
                        eff[pre] = (e_, math.sqrt(max(e_ * (1 - e_), 1e-12) / n_), k_, n_)
                MD.append("| efficiency (detected/attempted) | " + " | ".join(f"{eff[p][0]:.3f} ± {eff[p][1]:.3f} ({eff[p][2]}/{eff[p][3]})" for p in have if st[p]) + " |" +
                          "".join(" |" for p in tcols))
                for k in PROPS:
                    cells, tests = [], []
                    vals = {pre: [p.get(k, np.nan) for p in st[pre] if p["ok"]] for pre in have if st[pre]}
                    for pre in vals:
                        mu, se, sg, nn = mean_sem(vals[pre]); cells.append(f"{fmt(mu)} ± {fmt(se, 2)} ({fmt(sg, 3)})")
                        srow.append({"case": cid, "position": pos, "method": pre, "property": k, "n": nn, "mean": mu, "sem": se, "std": sg,
                                     "efficiency": eff.get(pre, (np.nan,))[0]})
                    for pre in vals:
                        if pre == ref or ref not in vals or from_paired:
                            continue
                        t_, pw = welch(vals[pre], vals[ref]); D, pk = ks2(vals[pre], vals[ref])
                        tests.append(f"{fmt(pw, 2)} / {fmt(pk, 2)}")
                        for r_ in srow[::-1]:
                            if r_["method"] == pre and r_["property"] == k:
                                r_.update({"ref": ref, "welch_t": t_, "welch_p": pw, "ks_D": D, "ks_p": pk}); break
                        if k == "Qe_hit [fC]":
                            mr, mm = mean_sem(vals[ref])[0], mean_sem(vals[pre])[0]
                            ov[f"stat {pre} Qe_hit rel%"] = 100 * (mm - mr) / abs(mr) if mr else float("nan"); ov[f"stat {pre} Welch p"] = pw
                    MD.append(f"| {k} | " + " | ".join(cells) + " |" + "".join(f" {t} |" for t in tests))
                MD += ["", "p < 0.05 in both tests: the methods give a different distribution of that property at this position.", ""]
                with open(os.path.join(out, f"stat_{tag}.csv"), "w", newline="") as fh:
                    keys = list(dict.fromkeys(k for r_ in srow for k in r_))
                    wr = csv.DictWriter(fh, fieldnames=keys); wr.writeheader(); wr.writerows(srow)
            overview.append(ov)

            # ---- plots (a plotting problem must not stop the tables of the other positions)
            try:
                plot_case(plt, (cid, pos, have, ev_by, pr, ref, a, out))
            except Exception as ex:
                print(f"WARNING: plot {cid} {pos} failed: {ex}")
            print(f"{cid} {pos}: {cnt}")
    if not overview:
        sys.exit("no events found (./run.sh signals <method> paired|stat <IDs>; folders cases/<method>/case_<ID>/signals/<position>/)")
    keys = list(dict.fromkeys(k for o in overview for k in o))
    with open(os.path.join(out, "overview.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=keys); wr.writeheader(); wr.writerows(overview)
    OV = ["# Overview", "", "| " + " | ".join(keys) + " |", "|" + "---|" * len(keys)]
    for o in overview:
        OV.append("| " + " | ".join(fmt(o.get(k)) if isinstance(o.get(k), float) else str(o.get(k, "-")) for k in keys) + " |")
    open(os.path.join(out, "signals.md"), "w").write("\n".join(MD[:5] + OV + [""] + MD[5:]) + "\n")
    print(f"wrote {out}/signals.md, overview.csv, events_*.csv, paired_*.csv, stat_*.csv, plots/")


if __name__ == "__main__":
    main()
