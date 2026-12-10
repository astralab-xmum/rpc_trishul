import os as _os
import re
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_REPO = _HERE
while not _os.path.isfile(_os.path.join(_REPO, "CITATION.cff")) and _os.path.dirname(_REPO) != _REPO: _REPO = _os.path.dirname(_REPO)
DATA = _os.environ.get("RPC_DATA", _os.path.join(_REPO, "data"))   # see README.md
_os.chdir(_HERE)
_os.makedirs(_REPO + "/figures/out", exist_ok=True)
"""Figures of the study. One block per figure:  python3 figs_main.py [block ...]  (no argument: all blocks).
Output: figures/out/<name>.pdf"""
import sys, json, csv, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter
sys.path.insert(0, _REPO + "/analysis/signals")
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Latin Modern Roman", "DejaVu Serif"],
    "mathtext.fontset": "cm", "font.size": 9.5, "axes.labelsize": 10, "axes.titlesize": 10,
    "legend.fontsize": 8.5, "xtick.labelsize": 9, "ytick.labelsize": 9, "lines.markersize": 5,
    "axes.linewidth": 0.8, "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "axes.unicode_minus": True,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.03, "pdf.fonttype": 42})
INK = "#1F1F2E"; INK2 = "#5F6170"; GRID = "#E2E2EE"; NAVY = "#1A1A5E"; XBLUE = "#3333B3"
CE, CN, CP = "#1F1F2E", "#257DE0", "#F47230"        # Elmer, neBEM, ParaPlate
CPC = "#1E7B4A"                                        # ParaPlate + gap correction
OUT = _REPO + "/figures/out/"
import os; os.makedirs(OUT, exist_ok=True)
def save(fig, n): fig.savefig(OUT + n + ".pdf"); plt.close(fig)
ORDER = ["V01", "V04", "V08", "V06", "V02", "V07"]   # grouped by gap, increasing gap
LAY = {"V01": (3, 2.8, 0.2), "V02": (3, 2.6, 0.5), "V04": (5, 1.6, 0.2), "V06": (7, 1.0, 0.3), "V08": (9, 0.8, 0.2), "V07": (7, 0.7, 0.65)}
which = sys.argv[1:] or re.findall(r'^if "(\w+)" in which:', open(__file__).read(), re.M)   # no argument: every block

# ---------------------------------------------------------------- map -> signal
if "mapsig" in which:
    d = json.load(open(_REPO + "/analysis/signals/mapsig_both.json"))
    POSL = ["centre", "strip edge", "gap centre", "strip end", "spacer edge", "near spacer"]
    MK = {"centre": "o", "strip edge": "^", "gap centre": "s", "strip end": "D", "spacer edge": "v", "near spacer": "P"}
    labels = [p for c in ORDER for p in POSL]
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.05))
    for ax, key, xl in zip(axs, ("dVw", "Ew_weighted"),
                           (r"map: $\delta(\Delta V_w)$ (%)", r"map: $\delta\langle\partial_yV_w\rangle_\alpha$ (%)")):
        ax.plot([-90, 20], [-90, 20], color=INK2, lw=0.9, ls="--", zorder=1)
        for m, col in (("paraplate", CP), ("nebem2", CN)):
            a = np.array(d[key][m])
            for p in POSL:
                k = [i for i, l in enumerate(labels) if l == p]
                ax.plot(a[k, 0], a[k, 1], ls="none", marker=MK[p], ms=4.9 if m == "paraplate" else 6,
                        mfc=col if m == "paraplate" else "white", mec=col, mew=1.2, zorder=3)
            if m == "paraplate":
                kfit = np.polyfit(a[:, 0], a[:, 1], 1); r = np.corrcoef(a[:, 0], a[:, 1])[0, 1]
                rms = np.sqrt(np.mean((a[:, 1] - a[:, 0]) ** 2))
                ax.text(0.04, 0.96, f"ParaPlate: slope {kfit[0]:.3f}\n$r$ = {r:.4f}, rms {rms:.1f} %",
                        transform=ax.transAxes, va="top", fontsize=8.3, color=CP)
        ax.set_xlim(-90, 20); ax.set_ylim(-90, 20); ax.set_aspect("equal")
        ax.set_xlabel(xl); ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
    axs[0].set_ylabel(r"signal: paired $\delta Q_\mathrm{hit}$ (%)")
    axs[0].set_title(r"(a) potential difference across the gas", fontsize=8.3)
    axs[1].set_title(r"(b) avalanche-weighted field", fontsize=8.3)
    h = [Line2D([], [], ls="none", marker=MK[p], ms=4.9, mfc=INK2, mec=INK2) for p in POSL]
    h += [Line2D([], [], ls="none", marker="o", ms=4.9, mfc=CP, mec=CP), Line2D([], [], ls="none", marker="o", ms=4.9, mfc="white", mec=CN, mew=1.2)]
    fig.legend(h, POSL + ["ParaPlate", "neBEM"], loc="center left", bbox_to_anchor=(0.985, 0.5), frameon=False, fontsize=8.3)
    fig.subplots_adjust(wspace=0.22); save(fig, "t_mapsig")

# ---------------------------------------------------------------- timing
if "timing" in which:
    T = json.load(open(_REPO + "/analysis/signals/nino.json"))["timing"]
    ch = json.load(open(_REPO + "/analysis/signals/charge.json"))
    POS = [("centre", "o", "centre"), ("strip_edge", "^", "strip edge"), ("gap_centre", "s", "gap centre")]
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.85), gridspec_kw={"width_ratios": [1.15, 1]})
    ax = axs[0]; x = np.arange(len(ORDER))
    for j, (p, mk, pl) in enumerate(POS):
        xo = x + (j - 1) * 0.22
        ax.plot(xo, [T[f"{c}|{p}"]["raw_elmer_sigwc"] for c in ORDER], ls="none", marker=mk, ms=5.6, mfc="white", mec=XBLUE, mew=1.4)
        ax.plot(xo, [T[f"{c}|{p}"]["nino_elmer_sigwc"] for c in ORDER], ls="none", marker=mk, ms=5.6, mfc=XBLUE, mec=XBLUE)
    ax.set_xticks(x); ax.set_xticklabels(ORDER); ax.set_ylim(0.5, 1.85)
    ax.set_ylabel(r"$\sigma_t$ after slewing correction (ns)"); ax.set_xlabel("layout  (strip width decreasing $\\rightarrow$)")
    ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.set_title("(a) time resolution, Elmer fields", fontsize=8.3)
    h = [Line2D([], [], ls="none", marker=mk, ms=5.6, mfc=INK2, mec=INK2) for _, mk, _ in POS]
    h += [Line2D([], [], ls="none", marker="o", ms=5.6, mfc="white", mec=XBLUE, mew=1.4), Line2D([], [], ls="none", marker="o", ms=5.6, mfc=XBLUE, mec=XBLUE)]
    ax.legend(h, [pl for *_, pl in POS] + ["unshaped current, charge-corrected", "NINO, ToT-corrected"],
              ncol=2, loc="upper left", fontsize=8.3, frameon=False, columnspacing=0.8, handletextpad=0.3)
    ax = axs[1]
    dq = np.linspace(-0.82, 0.05, 200)
    ax.plot(100 * dq, -np.log1p(dq) / 0.554, color=INK2, lw=1.2, ls="--", label=r"$-\ln(1+\delta)/(\alpha_\mathrm{eff}v_e)$")
    X, Yr, Yn, Yw = [], [], [], []
    for c in ORDER:
        for p, mk, _ in POS:
            X.append(ch[f"{c}|{p}"]["paraplate"]["dqh_med"]); r = T[f"{c}|{p}"]
            Yr.append(r["raw_paraplate_dt"]); Yn.append(r["nino_paraplate_dt"]); Yw.append(r["nino_paraplate_dt_wc"])
    ax.plot(X, Yr, ls="none", marker="o", ms=5.2, mfc="white", mec=CP, mew=1.4, label="unshaped, leading edge")
    ax.plot(X, Yn, ls="none", marker="o", ms=5, mfc=CP, mec=CP, label="NINO, leading edge")
    ax.plot(X, Yw, ls="none", marker="x", ms=4.9, mec=NAVY, mew=1.4, label="NINO, after ToT correction")
    ax.axhline(0, color=INK2, lw=0.6)
    ax.set_xlabel(r"ParaPlate paired $\delta Q_\mathrm{hit}$ (%)"); ax.set_ylabel(r"$t_\mathrm{ParaPlate}-t_\mathrm{Elmer}$ (ns)")
    ax.set_title("(b) timing shift from the weighting field", fontsize=8.3)
    ax.legend(loc="upper right", fontsize=8.3, frameon=False); ax.set_xlim(-85, 5); ax.set_ylim(-0.3, 3.3)
    ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
    fig.subplots_adjust(wspace=0.28); save(fig, "t_timing")

# ---------------------------------------------------------------- position
if "position" in which:
    P = json.load(open(_REPO + "/analysis/signals/nino.json"))["position"]
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.85), gridspec_kw={"width_ratios": [1, 1]})
    ax = axs[0]
    pch = np.array([P[c]["pitch_cm"] for c in ORDER]) * 10
    o = np.argsort(pch); pp = pch[o]
    ax.plot(pp, pp / np.sqrt(12), color=INK2, lw=1.0, ls=":", label=r"$p/\sqrt{12}$ (one strip)")
    for m, col, nmx in (("elmer", CE, "Elmer"), ("nebem2", CN, "neBEM"), ("paraplate", CP, "ParaPlate")):
        yq = np.array([10 * P[c][m]["rms_q"] for c in ORDER])[o]; yt = np.array([10 * P[c][m]["rms_tot"] for c in ORDER])[o]
        mk = "s" if m == "nebem2" else "o"; lw_ = 0.9 if m == "nebem2" else 1.2
        ax.plot(pp, yq, color=col, lw=lw_, ls="-", marker=mk, ms=4.8, mfc="white", mec=col, mew=1.2, label=f"{nmx}, unshaped")
        ax.plot(pp, yt, color=col, lw=lw_, ls="--", marker=mk, ms=4.2, mfc=col, mec=col, label=f"{nmx}, NINO")
    ax.set_xlabel("strip pitch $p$ (mm)"); ax.set_ylabel("rms residual $x_\\mathrm{rec}-x_0$ (mm)")
    ax.set_title("(a) centroid resolution, uniform scan", fontsize=8.3)
    ax.legend(loc="upper left", fontsize=7.2, frameon=False, ncol=1); ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.set_xlim(8, 33); ax.set_ylim(0, 9.5)
    ax.text(0.97, 0.04, "neBEM (squares) overlaps Elmer", transform=ax.transAxes, ha="right", fontsize=8.3, color=CN)
    ax = axs[1]; c = "V06"; pc = P[c]["pitch_cm"]
    for m, col, nmx in (("elmer", CE, "Elmer"), ("nebem2", CN, "neBEM"), ("paraplate", CP, "ParaPlate")):
        R = P[c][m]["rec"]; x0 = np.array(R["x0"]) / pc
        for key, ls, mf, lab in (("x_q", "-", "white", "unshaped"), ("x_tot", "--", col, "NINO")):
            xr = np.array(R[key]) / pc; ok = np.isfinite(xr)
            b = np.linspace(0, 0.5, 11); idx = np.digitize(x0[ok], b) - 1
            xm = [(b[i] + b[i + 1]) / 2 for i in range(10)]; ym = [np.mean(xr[ok][idx == i]) for i in range(10)]
            mk = "s" if m == "nebem2" else "o"
            ax.plot(xm, ym, color=col, ls=ls, marker=mk, ms=4.5 if mf == "white" else 3.8, mfc=mf, mec=col, mew=1.1, lw=1.0, label=f"{nmx}, {lab}")
    ax.plot([0, 0.5], [0, 0.5], color=INK2, lw=0.9, ls=":", label="ideal")
    w, g = LAY[c][1], LAY[c][2]
    ax.axvspan(w / 2 / pc, 0.5, color=GRID, zorder=0); ax.text(0.47, 0.03, "gap", ha="right", fontsize=8.3, color=INK2)
    ax.set_xlabel(r"true position $x_0/p$"); ax.set_ylabel(r"mean reconstructed $x_\mathrm{rec}/p$")
    ax.set_title(f"(b) response across the strip, {c} ($p$ = {10*pc:.0f} mm)", fontsize=8.3)
    ax.set_xlim(0, 0.5); ax.set_ylim(0, 0.5); ax.legend(loc="upper left", fontsize=7.2, frameon=False, ncol=1, handlelength=2.0)
    ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
    fig.subplots_adjust(wspace=0.27); save(fig, "t_position_v1")

# ---------------------------------------------------------------- accuracy vs cost (grouped bars)
if "cost" in which:
    d = json.load(open(_REPO + "/analysis/fields/cmp3.json"))
    REG = ["strip plateau", "strip edges", "gap centre", "neighbour strips", "near spacer", "strip ends"]
    SOLV = [("Elmer s=1.4", "#8C8CD9", r"Elmer, $s$ = 1.4 (1.5 min)"), ("Elmer prod", XBLUE, "Elmer, production (3–20 min)"),
            ("neBEM aligned", CN, "neBEM, production (42–233 min)"), ("ParaPlate", CP, "ParaPlate ($\\approx$1 min)"),
            ("ParaPlate + gap model", CPC, "ParaPlate + gap correction")]
    fig, ax = plt.subplots(figsize=(7.2, 2.6))
    W = 0.16
    for k, (sn, col, lab) in enumerate(SOLV):
        med, lo, hi = [], [], []
        for rg in REG:
            v = [d[c]["res"][sn]["dVw"][rg]["rms"] for c in d if rg in d[c]["res"][sn]["dVw"]]
            med.append(np.median(v) if v else np.nan); lo.append(min(v) if v else np.nan); hi.append(max(v) if v else np.nan)
        x = np.arange(len(REG)) + (k - 2) * W
        med = np.array(med); ax.bar(x, med, W * 0.92, color=col, label=lab, zorder=2)
        ax.errorbar(x, med, yerr=[med - np.array(lo), np.array(hi) - med], fmt="none", ecolor=INK, elinewidth=0.8, capsize=2, zorder=3)
    ax.set_yscale("log"); ax.set_ylim(0.03, 60)
    ax.set_xticks(np.arange(len(REG))); ax.set_xticklabels([r.replace(" ", "\n", 1) if r in ("neighbour strips",) else r for r in REG])
    ax.axhline(1, color=INK2, lw=0.8, ls=":"); ax.text(-0.45, 1.1, "1 %", color=INK2, fontsize=8.3, ha="left")
    ax.set_ylabel(r"rms error of $\Delta V_w$ (%)")
    ax.set_yticks([0.1, 1, 10]); ax.set_yticklabels(["0.1", "1", "10"])
    ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.legend(loc="upper center", ncol=3, fontsize=8.3, frameon=False, bbox_to_anchor=(0.5, 1.22))
    ax.text(0.995, -0.2, "bars: median over layouts; whiskers: range. Gap centre: V02, V07 only.", transform=ax.transAxes, ha="right", fontsize=9, color=INK2)
    save(fig, "t_cost")

# ---------------------------------------------------------------- convergence: Elmer and neBEM
if "conv" in which:
    E = json.load(open(_REPO + "/analysis/convergence/elmer_ladder.json"))
    D = DATA + "/study/cases/"
    lad = {(x["id"], x["s"]): x for x in csv.DictReader(open(D + "elmer_ladder_timed/ladder.csv")) if x["status"] == "ok"}
    rows = [x for x in csv.DictReader(open(DATA + "/study/cases/nebem_v2/ladder_metrics.csv")) if x["variant"] == "aligned_nohc_cell"]
    sol = {(x["id"], round(float(x["e"]), 6)): x for x in csv.DictReader(open(D + "nebem_v2/solves.csv")) if x["variant"] == "aligned_nohc_cell"}
    PROD = {"V01": 0.28, "V02": 0.216667, "V04": 0.266667, "V06": 0.333333, "V07": 0.233334, "V08": 0.200000}
    COL = dict(zip(ORDER, ["#1A1A5E", "#3333B3", "#257DE0", "#00A3A3", "#1E7B4A", "#B03A2E"]))
    MKS = dict(zip(ORDER, "osD^vP"))
    fig, axs = plt.subplots(1, 3, figsize=(7.6, 2.45), gridspec_kw={"width_ratios": [1, 1, 1.2]})
    S = ["1.4", "1.0", "0.7"]; EL = []
    for c in ORDER:
        N = [float(lad[(c, s)]["nodes"]) / 1e6 for s in S]; y = [E[c]["vs_finest"][s]["s"] for s in S]
        axs[0].plot(N, y, color=COL[c], marker=MKS[c], ms=4.5, lw=1.2, label=c)
        best = {int(x["elements"]): x for x in rows if x["id"] == c}; r = sorted(best.items())
        n = np.array([k for k, _ in r]); e = np.array([float(x["L2_s"]) for _, x in r])
        axs[1].plot(n, e, color=COL[c], marker=MKS[c], ms=4.5, lw=1.2, label=c)
        sp = min(((k, v) for k, v in sol.items() if k[0] == c), key=lambda t: abs(t[0][1] - PROD[c]))[1]
        npd = int(sp["elements"]); axs[1].plot([npd], [float(best[npd]["L2_s"])], marker="o", ms=9.1, mfc="none", mec=COL[c], mew=1.4)
        ts = [(int(v["elements"]), float(v["wall_s"]) / 60) for k, v in sol.items() if k[0] == c]
        ts.sort(); axs[2].plot([t[0] for t in ts], [t[1] for t in ts], ls="none", marker=MKS[c], ms=4.2, color=COL[c])
        Ne = [float(lad[(c, s)]["nodes"]) for s in ["1.4", "1.0", "0.7", "0.5"]]; te = [float(lad[(c, s)]["total_s"]) / 60 for s in ["1.4", "1.0", "0.7", "0.5"]]
        axs[2].plot(Ne, te, ls="none", marker=MKS[c], ms=4.2, mfc="white", mec=COL[c], mew=1.1); EL.extend(zip(Ne, te))
    axs[0].set_xscale("log"); axs[0].set_yscale("log"); axs[0].set_xlim(0.6, 9); axs[0].set_ylim(0.01, 1.5)
    axs[0].set_xlabel(r"FEM nodes $N_\mathrm{nodes}$ ($10^6$)"); axs[0].set_ylabel(r"rms error $\epsilon(\Delta V_w)$ (%)")
    axs[0].set_title(r"(a) Elmer: $s$ = 1.4, 1.0, 0.7 vs $s$ = 0.5", fontsize=8.3)
    axs[0].set_xticks([1, 2, 5]); axs[0].set_xticklabels(["1", "2", "5"])
    axs[1].set_xscale("log"); axs[1].set_yscale("log"); axs[1].set_xlim(3.2e3, 3.3e4); axs[1].set_ylim(0.1, 6)
    axs[1].set_xlabel(r"boundary elements $N$"); axs[1].set_title("(b) neBEM vs Elmer reference", fontsize=8.3)
    axs[1].set_xticks([5e3, 1e4, 2e4]); axs[1].set_xticklabels(["5000", "10 000", "20 000"])
    axs[1].text(0.97, 0.95, "circles: production", transform=axs[1].transAxes, ha="right", va="top", fontsize=8.3, color=INK2)
    nn = np.logspace(np.log10(2.5e3), np.log10(3.2e4), 50)
    allp = [(int(v["elements"]), float(v["wall_s"]) / 60) for v in sol.values() if int(v["elements"]) > 8000]
    a = np.polyfit(np.log([p[0] for p in allp]), np.log([p[1] for p in allp]), 1); print("time exponent", a[0])
    ae = np.polyfit(np.log([p[0] for p in EL]), np.log([p[1] for p in EL]), 1); print("elmer exponent", ae[0])
    axs[2].plot(nn, np.exp(np.polyval(a, np.log(nn))), color=CN, ls="--", lw=1.1, zorder=0)
    ne = np.logspace(np.log10(6e5), np.log10(2e7), 50)
    axs[2].plot(ne, np.exp(np.polyval(ae, np.log(ne))), color=CE, ls="--", lw=1.1, zorder=0)
    axs[2].text(4.5e4, 160, "neBEM (4 threads)\n" + fr"$t\propto N^{{{a[0]:.2f}}}$", fontsize=7.5, color=CN, ha="left", va="center")
    axs[2].text(1.5e5, 20, "Elmer (1 process)\n" + fr"$t\propto N^{{{ae[0]:.2f}}}$", fontsize=7.5, color=CE, ha="left", va="center")
    axs[2].set_xscale("log"); axs[2].set_yscale("log"); axs[2].set_xlim(1.5e3, 3e7); axs[2].set_ylim(0.3, 600)
    axs[2].set_xlabel(r"unknowns $N$ (nodes or elements)"); axs[2].set_ylabel("wall time per strip (min)")
    axs[2].set_title("(c) cost per strip, log-log", fontsize=8.3)
    axs[2].set_xticks([1e4, 1e5, 1e6, 1e7]); axs[2].set_xticklabels(["$10^4$", "$10^5$", "$10^6$", "$10^7$"])
    for ax in axs:
        ax.grid(color=GRID, lw=0.6, which="major"); ax.set_axisbelow(True)
        ax.xaxis.set_minor_formatter(NullFormatter()); ax.yaxis.set_minor_formatter(NullFormatter())
    axs[1].set_yticks([0.2, 0.5, 1, 2, 5]); axs[1].set_yticklabels(["0.2", "0.5", "1", "2", "5"])
    axs[0].set_yticks([0.01, 0.1, 1]); axs[0].set_yticklabels(["0.01", "0.1", "1"])
    axs[2].set_yticks([1, 10, 100]); axs[2].set_yticklabels(["1", "10", "100"])
    h_, l_ = axs[0].get_legend_handles_labels(); fig.legend(h_, l_, ncol=6, fontsize=8.5, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 0.0))
    fig.subplots_adjust(wspace=0.3, bottom=0.3); save(fig, "t_conv")
    print("time exponent", a[0])

# ---------------------------------------------------------------- NINO example
if "nino" in which:
    sys.path.insert(0, _REPO + "/analysis/signals")
    import os as _o; _o.chdir(_REPO + "/analysis/signals")
    from load import load
    from scipy.signal import fftconvolve
    A = load(); E = A["elmer"]; tg = E["tg"]; dt = tg[1] - tg[0]
    TAU = 0.5; tt = np.arange(0, 15 * TAU, dt); hh = (tt / TAU) ** 2 * np.exp(-tt / TAU); hh = hh / (hh.max() / dt)
    sel = np.where((E["case"] == "V04") & (E["position"] == "centre"))[0]
    I = -E["wf"][sel, 0, 0, :].astype(float); S = fftconvolve(I, hh[None, :], axes=1)[:, :I.shape[1]]
    Q = I.sum(1) * dt; thr = 0.1 * np.median(S.max(1))
    k = sel[0]; i = int(np.argsort(Q)[len(Q) // 2 + 8])
    fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.55), gridspec_kw={"width_ratios": [1.3, 1]})
    ax = axs[0]
    ax.plot(tg, I[i], color=INK2, lw=1.0, label=r"induced current $i(t)$")
    ax.plot(tg, S[i], color=XBLUE, lw=1.8, label=r"NINO amplifier output")
    ax.axhline(thr, color="#B03A2E", lw=1.0, ls="--"); ax.text(27.6, thr * 1.25, "threshold", color="#B03A2E", fontsize=8, ha="right")
    ab = np.where(S[i] >= thr)[0]; t1, t2 = tg[ab[0]], tg[ab[-1]]
    ax.annotate("", (t1, thr * 0.55), (t2, thr * 0.55), arrowprops=dict(arrowstyle="<->", color=NAVY, lw=1.2))
    ax.text((t1 + t2) / 2, thr * 0.25, "ToT", ha="center", va="top", color=NAVY, fontsize=8.3)
    ax.plot([t1], [thr], marker="o", ms=4.5, color="#B03A2E"); ax.text(t1 - 0.4, thr * 1.6, r"$t_\mathrm{LE}$", ha="right", color="#B03A2E", fontsize=8.3)
    ax.set_xlim(8, 28); ax.set_ylim(-0.13, None); ax.set_xlabel(r"$t$ (ns)"); ax.set_ylabel(r"current (fC/ns), output (fC)")
    ax.legend(loc="upper left", frameon=False, fontsize=7.5, handlelength=1.5); ax.set_title("(a) one event, V04 strip centre", fontsize=8.3)
    ax = axs[1]
    tot = []
    for j in range(len(sel)):
        ab = np.where(S[j] >= thr)[0]; tot.append(tg[ab[-1]] - tg[ab[0]] if len(ab) else np.nan)
    ax.plot(Q, tot, ls="none", marker="o", ms=3.2, mfc="none", mec=XBLUE, mew=0.8)
    ax.set_xscale("log"); ax.set_xlabel(r"induced charge $Q$ (fC)"); ax.set_ylabel("ToT (ns)")
    ax.set_title("(b) ToT vs charge, 100 events", fontsize=8.3)
    for a in axs: a.grid(color=GRID, lw=0.6); a.set_axisbelow(True)
    ax.xaxis.set_minor_formatter(NullFormatter())
    fig.subplots_adjust(wspace=0.25); save(fig, "t_nino")

# ---------------------------------------------------------------- drift field
if "drift" in which:
    sys.path.insert(0, _REPO + "/solvers/common"); from stripio import Map
    from scipy.interpolate import RegularGridInterpolator as RGI
    U = DATA + "/"; P_ = U + "study/cases/"
    F = {"Elmer": U + "elmer_conv/conv_elmer/hGas_0.05/Elmer_hGas0.05_drift_field_XYZ.dat",
         "neBEM": P_ + "nebem_v2/drift/aligned_nohc_cell/solve_e0.24/neBEM_drift_field_XYZ.dat",
         "ParaPlate": P_ + "paraplate/case_V01/ParaPlate_drift_field_XYZ.dat"}
    ST = {"Elmer": dict(color=CE, ls="-", lw=2.0), "neBEM": dict(color=CN, ls="--", lw=1.8), "ParaPlate": dict(color=CP, ls="-", lw=1.8)}
    Mp = {k: Map(v) for k, v in F.items()}; iy = 10
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 3.1), sharex="col", gridspec_kw=dict(height_ratios=[1.5, 1], hspace=0.08, wspace=0.2))
    xs = np.linspace(-4.45, 4.45, 400); zs = np.linspace(0.6, 4.45, 300); ref = None
    for k, m in Mp.items():
        f = RGI((m.x, m.z), -m.Fy[:, iy, :] / 1e3)
        ex = f(np.c_[xs, np.full_like(xs, 2.25)]); ez = f(np.c_[np.zeros_like(zs), zs])
        if k == "Elmer": ref = (ex, ez)
        axs[0, 0].plot(xs, ex, label=k, **ST[k]); axs[0, 1].plot(zs, ez, **ST[k])
        if k != "Elmer": axs[1, 0].plot(xs, 100 * (ex / ref[0] - 1), **ST[k]); axs[1, 1].plot(zs, 100 * (ez / ref[1] - 1), **ST[k])
    for a in axs[0]: a.set_ylim(34.5, 43)
    for a in axs[1]: a.axhline(0, color=INK2, lw=0.6); a.set_ylim(-4, 14)
    axs[0, 0].set_ylabel(r"$|E_y|$, mid-gap (kV/cm)"); axs[1, 0].set_ylabel("diff. to Elmer (%)")
    axs[1, 0].set_xlabel(r"$x$ (cm) at $z$ = 2.25 cm  (frame at $|x|$ = 4.5 cm)"); axs[1, 1].set_xlabel(r"$z$ (cm) at $x$ = 0  (spacer face at 0.55 cm, frame at 4.5 cm)")
    for a in axs[:, 1]: a.axvspan(0.5, 0.55, color="#8C8C8C", lw=0)
    axs[0, 0].set_title("(a) across the strips", fontsize=8.3); axs[0, 1].set_title("(b) along the strip, from the spacer to the frame", fontsize=8.3)
    axs[0, 0].legend(loc="lower center", ncol=3, frameon=False)
    for a in axs.flat: a.grid(color=GRID, lw=0.6); a.set_axisbelow(True)
    save(fig, "t_drift")

GAPLAB = {"V01": "V01", "V04": "V04", "V08": "V08", "V06": "V06", "V02": "V02", "V07": "V07"}
def case_axis(ax, rot=0):
    x = np.arange(6); ax.set_xticks(x)
    ax.set_xticklabels([f"{c}\n{LAY[c][2]:g}" for c in ORDER], fontsize=8)
    ax.text(-0.02, -0.075, "", transform=ax.transAxes)
    for xb in (2.5, 3.5, 4.5): ax.axvline(xb, color=GRID, lw=0.8, zorder=0)
    return x

# ---------------------------------------------------------------- time resolution
if "sigt" in which:
    T = json.load(open(_REPO + "/analysis/signals/nino.json"))["timing"]
    POS = [("centre", "centre"), ("strip_edge", "strip edge"), ("gap_centre", "gap centre")]
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.75), gridspec_kw={"width_ratios": [1.05, 1]})
    ax = axs[0]
    KEYS = [("raw_elmer_sig", "unshaped, no correction", "#C9C9E8", None), ("raw_elmer_sigwc", r"unshaped, $\ln Q$ correction", "#8C8CD9", None),
            ("nino_elmer_sig", "NINO, no correction", "#9CC3F0", None), ("nino_elmer_sigwc", "NINO, ToT correction", NAVY, None)]
    W = 0.19
    for k, (key, lab, col, _) in enumerate(KEYS):
        v = np.array([[T[f"{c}|{p}"][key] for c in ORDER] for p, _ in POS])
        m = v.mean(1); lo = m - v.min(1); hi = v.max(1) - m
        x = np.arange(3) + (k - 1.5) * W
        ax.bar(x, m, W * 0.9, color=col, label=lab, zorder=2)
        ax.errorbar(x, m, yerr=[lo, hi], fmt="none", ecolor=INK, elinewidth=0.8, capsize=2, zorder=3)
    ax.set_xticks(range(3)); ax.set_xticklabels([l for _, l in POS]); ax.set_ylim(0, 3.1)
    ax.set_ylabel(r"$\sigma_t$ (ns)"); ax.set_title("(a) Elmer fields: mean over 6 layouts (bars: range)", fontsize=8.6)
    ax.legend(loc="upper center", ncol=2, fontsize=7.2, frameon=False, columnspacing=0.8, handlelength=1.2, bbox_to_anchor=(0.5, 1.0))
    ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax = axs[1]
    MK = {"centre": "o", "strip_edge": "^", "gap_centre": "s"}
    x = case_axis(ax)
    for m, col, off in (("nebem2", CN, -0.12), ("paraplate", CP, 0.12)):
        for p, pl in POS:
            y = [1000 * (T[f"{c}|{p}"][f"nino_{m}_sigwc"] - T[f"{c}|{p}"]["nino_elmer_sigwc"]) for c in ORDER]
            ax.plot(x + off, y, ls="none", marker=MK[p], ms=4.8, mfc=col if m == "paraplate" else "white", mec=col, mew=1.1)
    ax.axhline(0, color=INK2, lw=0.7)
    ax.set_ylabel(r"$\sigma_t-\sigma_t^\mathrm{Elmer}$ (ps)"); ax.set_xlabel("layout,  gap $g$ (cm)", fontsize=8.5)
    ax.set_title("(b) solver effect on $\\sigma_t$ (NINO, ToT-corrected)", fontsize=8.6); ax.set_ylim(-80, 260)
    h = [Line2D([], [], ls="none", marker=MK[p], ms=4.8, mfc=INK2, mec=INK2) for p, _ in POS] + \
        [Line2D([], [], ls="none", marker="o", ms=4.8, mfc="white", mec=CN, mew=1.1), Line2D([], [], ls="none", marker="o", ms=4.8, mfc=CP, mec=CP)]
    ax.legend(h, [l for _, l in POS] + ["neBEM", "ParaPlate"], ncol=2, fontsize=7.2, frameon=False, loc="upper left")
    ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
    fig.subplots_adjust(wspace=0.3); save(fig, "t_sigt")

# ---------------------------------------------------------------- timing offset vs charge deficit
if "shift" in which:
    T = json.load(open(_REPO + "/analysis/signals/nino.json"))["timing"]
    ch = json.load(open(_REPO + "/analysis/signals/charge.json"))
    fig, ax = plt.subplots(figsize=(4.4, 2.85))
    d = np.linspace(0, 0.82, 200)
    ax.plot(100 * d, -np.log1p(-d) / 0.554, color=INK2, lw=1.1, ls="--", label=r"$-\ln(1+\delta)/(\alpha_\mathrm{eff}v_e)$")
    X, Yr, Yn, Yw, EF = [], [], [], [], []
    for c in ORDER:
        for p in ("centre", "strip_edge", "gap_centre"):
            r = T[f"{c}|{p}"]; X.append(-ch[f"{c}|{p}"]["paraplate"]["dqh_med"])
            Yr.append(r["raw_paraplate_dt"]); Yn.append(r["nino_paraplate_dt"]); Yw.append(r["nino_paraplate_dt_wc"]); EF.append(r["nino_paraplate_eff"])
    X = np.array(X); EF = np.array(EF)
    ax.plot(X, Yr, ls="none", marker="o", ms=6, mfc="white", mec=CP, mew=1.2, label="unshaped, leading edge")
    ax.plot(X, Yn, ls="none", marker="o", ms=3.4, mfc=CP, mec=CP, label="NINO, leading edge")
    ax.plot(X, Yw, ls="none", marker="x", ms=5.5, mec=NAVY, mew=1.2, label="NINO, after ToT correction")
    low = EF < 0.7
    for xx, yy, ee in zip(X[low], np.array(Yw)[low], EF[low]):
        ax.annotate(f"eff. {ee:.2f}", (xx, yy), (xx - 1, yy - 0.5), fontsize=7.2, color=NAVY, ha="center",
                    arrowprops=dict(arrowstyle="-", color=NAVY, lw=0.6))
    ax.axhline(0, color=INK2, lw=0.6)
    ax.set_xlabel(r"ParaPlate charge deficit $-\delta Q_\mathrm{hit}$ (%)"); ax.set_ylabel(r"$t_\mathrm{ParaPlate}-t_\mathrm{Elmer}$ (ns)")
    ax.legend(loc="upper left", fontsize=7.4, frameon=False); ax.set_xlim(-3, 85); ax.set_ylim(-0.3, 3.4)
    ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
    save(fig, "t_shift")

# ---------------------------------------------------------------- accuracy vs cost, every layout
if "cost6" in which:
    d = json.load(open(_REPO + "/analysis/fields/cmp3.json"))
    REG = ["strip plateau", "strip edges", "gap centre", "neighbour strips", "near spacer", "strip ends"]
    SOLV = [("Elmer s=1.4", "#8C8CD9", "o", r"Elmer $s$=1.4 (1.5 min)"), ("Elmer prod", XBLUE, "o", "Elmer production (3-20 min)"),
            ("neBEM aligned", CN, "s", "neBEM production (42-233 min)"), ("ParaPlate", CP, "D", r"ParaPlate ($\approx$1 min)"),
            ("ParaPlate + gap model", CPC, "^", "ParaPlate + gap correction")]
    fig, axs = plt.subplots(2, 3, figsize=(7.4, 3.75), sharey=True)
    for ax, rg in zip(axs.flat, REG):
        x = np.arange(6)
        for k, (sn, col, mk, lab) in enumerate(SOLV):
            y = [d[c]["res"][sn]["dVw"].get(rg, {}).get("rms", np.nan) if c in d else np.nan for c in ORDER]
            ax.plot(x + (k - 2) * 0.09, y, ls="-", lw=0.7, marker=mk, ms=3.8, color=col, mfc=col, label=lab)
        ax.set_yscale("log"); ax.set_ylim(0.03, 60); ax.set_title(rg, fontsize=8.8, pad=2)
        ax.set_xticks(x); ax.set_xticklabels(ORDER, fontsize=7.2)
        for xb in (2.5, 3.5, 4.5): ax.axvline(xb, color=GRID, lw=0.8, zorder=0)
        ax.axhline(1, color=INK2, lw=0.6, ls=":")
        ax.set_yticks([0.1, 1, 10]); ax.set_yticklabels(["0.1", "1", "10"]); ax.yaxis.set_minor_formatter(NullFormatter())
    for a in axs[:, 0]: a.set_ylabel(r"rms error of $\Delta V_w$ (%)", fontsize=8.5)
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=5, fontsize=7.0, frameon=False, bbox_to_anchor=(0.5, -0.03), handlelength=1.6, columnspacing=0.8)
    fig.text(0.5, 0.075, r"layouts grouped by gap:  $g$ = 0.2 cm (V01, V04, V08) | 0.3 cm (V06) | 0.5 cm (V02) | 0.65 cm (V07)", ha="center", fontsize=7.6, color=INK2)
    fig.subplots_adjust(hspace=0.38, wspace=0.08, bottom=0.2)
    save(fig, "t_cost6")

# ---------------------------------------------------------------- drift field map (x-z at mid-gap and y-z through the spacer)
if "driftmap" in which:
    sys.path.insert(0, _REPO + "/solvers/common"); from stripio import Map
    U = DATA + "/"
    m = Map(U + "elmer_conv/conv_elmer/hGas_0.05/Elmer_hGas0.05_drift_field_XYZ.dat")
    E = -m.Fy / 1e3
    iy = len(m.y) // 2
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw={"width_ratios": [1, 1.25]})
    ax = axs[0]
    im = ax.pcolormesh(m.x, m.z, E[:, iy, :].T, cmap="viridis", vmin=36, vmax=42.2, shading="auto", rasterized=True)
    ax.contour(m.x, m.z, E[:, iy, :].T, levels=[40, 41.5], colors="white", linewidths=0.6)
    ax.set_aspect("equal"); ax.set_xlabel("$x$ (cm)"); ax.set_ylabel("$z$ (cm)")
    ax.set_title("(a) $|E_y|$ at mid-gap, plane $y$ = 1 mm", fontsize=8.8)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03); cb.set_label("kV/cm", fontsize=8.5)
    ax.text(0, 0.95, "spacer", ha="center", color="white", fontsize=7.5); ax.text(0, -4.85, "frame", ha="center", va="bottom", color="white", fontsize=7.5)
    ax = axs[1]
    ix = np.argmin(np.abs(m.x))
    zz = m.z; yy = m.y * 10
    sel = zz >= 0
    im2 = ax.pcolormesh(zz[sel], yy, E[ix][:, sel], cmap="viridis", vmin=36, vmax=42.2, shading="auto", rasterized=True)
    ax.contour(zz[sel], yy, E[ix][:, sel], levels=[40, 41.5], colors="white", linewidths=0.6)
    ax.set_xlabel("$z$ (cm) at $x$ = 0"); ax.set_ylabel("$y$ in the gas (mm)")
    ax.set_title("(b) $|E_y|$ across the gap, from the spacer to the frame", fontsize=8.8)
    ax.axvspan(-0.05, 0.55, color="#9A9A9A", zorder=3); ax.text(0.27, yy.mean(), "spacer", rotation=90, ha="center", va="center", fontsize=7.5, zorder=4)
    ax.set_xlim(0, 5); 
    fig.subplots_adjust(wspace=0.55); save(fig, "t_driftmap")
    print("x", m.x.min(), m.x.max(), "y", m.y.min(), m.y.max(), "z", m.z.min(), m.z.max(), E.shape)

# ---------------------------------------------------------------- cluster size
if "cluster" in which:
    C = json.load(open(_REPO + "/analysis/signals/cluster.json"))
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.6), sharey=True)
    for ax, (p, pl) in zip(axs, (("strip_edge", "(a) track at the strip edge"), ("gap_centre", "(b) track at the gap centre"))):
        x = case_axis(ax)
        for m, col, mk, lab, mf in (("elmer", CE, "o", "Elmer", CE), ("nebem2", CN, "s", "neBEM", "white"), ("paraplate", CP, "D", "ParaPlate", CP)):
            y = [C[f"{c}|{p}"][f"{m}_f2_0.05"] for c in ORDER]
            ax.plot(x, y, ls="-", lw=0.8, marker=mk, ms=5 if m != "nebem2" else 6, color=col, mfc=mf, mec=col, mew=1.1, label=lab)
        ax.set_title(pl, fontsize=9); ax.set_ylim(0, 1.05); ax.set_xlabel("layout,  gap $g$ (cm)", fontsize=8.5)
        ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
    axs[0].set_ylabel("fraction of 2-strip clusters"); axs[0].legend(loc="lower left", fontsize=7.8, frameon=False)
    fig.subplots_adjust(wspace=0.08); save(fig, "t_cluster")

# ---------------------------------------------------------------- layouts, 2 x 3
if "layouts" in which:
    from matplotlib.patches import Rectangle
    PMK = {"centre": "o", "strip_edge": "s", "gap_centre": "D", "near_boundary": "^", "strip_end": "v", "spacer_edge": "<", "spacer_near": ">"}
    PL = {"centre": "centre", "strip_edge": "strip edge", "gap_centre": "gap centre", "near_boundary": "near frame", "strip_end": "strip end", "spacer_edge": "spacer edge", "spacer_near": "near spacer"}
    fig, axs = plt.subplots(2, 3, figsize=(4.4, 3.35), sharex=True, sharey=True)
    for ax, c in zip(axs.flat, ORDER):
        n, w, g = LAY[c]; p = w + g
        ax.add_patch(Rectangle((-5, -5), 10, 10, fc="#C9C9C9", ec="none")); ax.add_patch(Rectangle((-4.5, -4.5), 9, 9, fc="white", ec="none"))
        for k in range(n):
            xc = (k - (n - 1) / 2) * p; ax.add_patch(Rectangle((xc - w / 2, -4.5), w, 9, fc="#F8D9C2", ec="#C0602A", lw=0.4))
        ax.add_patch(Rectangle((-0.55, -0.55), 1.1, 1.1, fc="#8C8C8C", ec="none"))
        ax.plot([0, p / 2], [2.25, 2.25], color=CPC, lw=2.0, solid_capstyle="butt", zorder=4)
        pos = {"centre": (0, 2.25), "strip_edge": (w / 2, 2.25), "gap_centre": (w / 2 + g / 2, 2.25), "near_boundary": (4.15, 2.25), "strip_end": (0, 4.15), "spacer_edge": (0, 0.65), "spacer_near": (0, 0.85)}
        for q, (xx, zz) in pos.items(): ax.plot(xx, zz, PMK[q], ms=2.6, mfc="k", mec="white", mew=0.3, zorder=5)
        ax.set_xlim(-5, 5); ax.set_ylim(-5, 5); ax.set_aspect("equal"); ax.set_xticks([-4, 0, 4]); ax.set_yticks([-4, 0, 4])
        ax.set_title(f"{c}: {n}$\\times${w:g} cm, $g$ = {g:g}", fontsize=7.6, pad=2)
        ax.tick_params(labelsize=7)
    for a in axs[1]: a.set_xlabel("$x$ (cm)", fontsize=7.5)
    for a in axs[:, 0]: a.set_ylabel("$z$ (cm)", fontsize=7.5)
    h = [Line2D([], [], ls="none", marker=PMK[q], ms=3.5, mfc="k", mec="white", label=PL[q]) for q in PMK] + [Line2D([], [], color=CPC, lw=2, label="uniform scan")]
    fig.legend(handles=h, loc="lower center", ncol=4, fontsize=6.6, frameon=False, bbox_to_anchor=(0.5, -0.07), handletextpad=0.2, columnspacing=0.7)
    fig.subplots_adjust(wspace=0.08, hspace=0.25); save(fig, "t_layouts")

SCOL = {"Elmer s=1.4": "#8C8C8C", "Elmer prod": "#1F1F2E", "neBEM aligned": CN, "ParaPlate": CP, "ParaPlate + gap model": CPC}
SMK = {"Elmer s=1.4": "o", "Elmer prod": "o", "neBEM aligned": "s", "ParaPlate": "D", "ParaPlate + gap model": "^"}
SLAB = {"Elmer s=1.4": r"Elmer, coarse ($s$=1.4)", "Elmer prod": "Elmer, production", "neBEM aligned": "neBEM, production",
        "ParaPlate": "ParaPlate", "ParaPlate + gap model": "ParaPlate + gap correction"}
SORD = ["Elmer s=1.4", "Elmer prod", "neBEM aligned", "ParaPlate", "ParaPlate + gap model"]
REG6 = ["strip plateau", "strip edges", "gap centre", "neighbour strips", "near spacer", "strip ends"]
def cost_of(sn, c):
    D_ = DATA + "/study/cases/"
    lad = {(x["id"], x["s"]): x for x in csv.DictReader(open(D_ + "elmer_ladder_timed/ladder.csv")) if x["status"] == "ok"}
    sol = [x for x in csv.DictReader(open(D_ + "nebem_v2/solves.csv")) if x["variant"] == "aligned_nohc_cell"]
    PROD = {"V01": 0.28, "V02": 0.216667, "V04": 0.266667, "V06": 0.333333, "V08": 0.2, "V07": 0.233334}
    if sn == "Elmer s=1.4":
        r = lad[(c, "1.4")]; return sum(float(r[k]) for k in ("gmsh_s", "grid_s", "solve_s", "export_s")) / 60
    if sn == "Elmer prod": return 1213 / 60
    if sn == "neBEM aligned": return min((abs(float(x["e"]) - PROD[c]), float(x["wall_s"]) / 60) for x in sol if x["id"] == c)[1]
    if sn == "ParaPlate": return 1.0
    if sn == "ParaPlate + gap model": return 1.1
D4 = json.load(open(_REPO + "/analysis/fields/cmp4.json"))
def err(sn, c, rg): return D4[c]["res"][sn]["dVw"].get(rg, {}).get("rms", np.nan)
LMK = dict(zip(ORDER, ["o", "s", "D", "^", "v", "P"]))

if "costscatter" in which:     # accuracy vs cost, one panel per region, every layout
    fig, axs = plt.subplots(2, 3, figsize=(7.6, 3.6), sharex=True, sharey=True)
    for ax, rg in zip(axs.flat, REG6):
        for sn in SORD:
            xs = [cost_of(sn, c) for c in ORDER]; ys = [err(sn, c, rg) for c in ORDER]
            jit = {"ParaPlate": 0.88, "ParaPlate + gap model": 1.14}.get(sn, 1.0)
            for c, x_, y_ in zip(ORDER, xs, ys):
                ax.plot(x_ * jit, y_, ls="none", marker=LMK[c], ms=3.8, mfc=SCOL[sn], mec=SCOL[sn], alpha=0.9)
        ax.axhline(1, color=INK2, lw=0.6, ls=":")
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(0.005, 60); ax.set_xlim(0.6, 400)
        ax.set_title(rg, fontsize=9, pad=2); ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
        ax.set_yticks([0.01, 0.1, 1, 10]); ax.set_yticklabels(["0.01", "0.1", "1", "10"]); ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_xticks([1, 10, 100]); ax.set_xticklabels(["1", "10", "100"]); ax.xaxis.set_minor_formatter(NullFormatter())
    for a in axs[1]: a.set_xlabel("wall time per strip (min)", fontsize=9)
    for a in axs[:, 0]: a.set_ylabel(r"rms error of $\Delta V_w$ (%)", fontsize=9)
    h = [Line2D([], [], ls="none", marker="o", ms=5, mfc=SCOL[s], mec=SCOL[s]) for s in SORD] + \
        [Line2D([], [], ls="none", marker=LMK[c], ms=4.5, mfc="white", mec=INK) for c in ORDER]
    l = [SLAB[s] for s in SORD] + ORDER
    fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, -0.02), fontsize=7.4, frameon=False, ncol=6, columnspacing=0.9, handletextpad=0.2)
    fig.subplots_adjust(hspace=0.3, wspace=0.06, bottom=0.2); save(fig, "t_costscatter")

if "costheat" in which:        # heat table: median error per solver and region
    M_ = np.array([[np.nanmedian([err(sn, c, rg) for c in ORDER]) for rg in REG6] for sn in SORD])
    fig, ax = plt.subplots(figsize=(5.6, 2.3))
    from matplotlib.colors import LogNorm
    im = ax.imshow(M_, cmap="Blues", norm=LogNorm(0.01, 40), aspect="auto")
    for i in range(len(SORD)):
        for j in range(len(REG6)):
            v = M_[i, j]; ax.text(j, i, f"{v:.2f}" if v < 10 else f"{v:.0f}", ha="center", va="center", fontsize=8.5, color="white" if v > 2 else INK)
    ax.set_xticks(range(6)); ax.set_xticklabels([r.replace(" ", "\n") for r in REG6], fontsize=8)
    CL = {"Elmer s=1.4": "1.5 min", "Elmer prod": "20 min", "neBEM aligned": "42-233 min", "ParaPlate": "1 min", "ParaPlate + gap model": "1 min"}
    ax.set_yticks(range(len(SORD))); ax.set_yticklabels([SLAB[s] + f"  ({CL[s]})" for s in SORD], fontsize=8)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02); cb.set_label("median rms error (%)", fontsize=8)
    ax.tick_params(length=0); save(fig, "t_costheat")

if "cost6" in which or "costbars" in which:
    pass

if "cost6b" in which:          # small multiples per region, x = layout (all regions, all layouts)
    fig, axs = plt.subplots(2, 3, figsize=(7.4, 3.75), sharey=True)
    for ax, rg in zip(axs.flat, REG6):
        x = np.arange(6)
        for k, sn in enumerate(SORD):
            y = [err(sn, c, rg) for c in ORDER]
            ax.plot(x + (k - 2) * 0.08, y, ls="-", lw=0.7, marker=SMK[sn], ms=3.8, color=SCOL[sn], label=SLAB[sn])
        ax.set_yscale("log"); ax.set_ylim(0.005, 60); ax.set_title(rg, fontsize=8.8, pad=2)
        ax.set_xticks(x); ax.set_xticklabels(ORDER, fontsize=7.2)
        for xb in (2.5, 3.5, 4.5): ax.axvline(xb, color=GRID, lw=0.8, zorder=0)
        ax.axhline(1, color=INK2, lw=0.6, ls=":")
        ax.set_yticks([0.01, 0.1, 1, 10]); ax.set_yticklabels(["0.01", "0.1", "1", "10"]); ax.yaxis.set_minor_formatter(NullFormatter())
    for a in axs[:, 0]: a.set_ylabel(r"rms error of $\Delta V_w$ (%)", fontsize=8.5)
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=5, fontsize=7.0, frameon=False, bbox_to_anchor=(0.5, -0.03), handlelength=1.6, columnspacing=0.8)
    fig.subplots_adjust(hspace=0.38, wspace=0.08, bottom=0.16); save(fig, "t_cost6")

if "costbars" in which:
    fig, ax = plt.subplots(figsize=(7.2, 2.6)); W = 0.16
    for k, sn in enumerate(SORD):
        v = np.array([[err(sn, c, rg) for c in ORDER] for rg in REG6])
        med = np.nanmedian(v, 1); lo = med - np.nanmin(v, 1); hi = np.nanmax(v, 1) - med
        x = np.arange(6) + (k - 2) * W
        ax.bar(x, med, W * 0.92, color=SCOL[sn], label=SLAB[sn], zorder=2)
        ax.errorbar(x, med, yerr=[lo, hi], fmt="none", ecolor=INK, elinewidth=0.7, capsize=1.5, zorder=3)
    ax.set_yscale("log"); ax.set_ylim(0.005, 60); ax.set_xticks(range(6)); ax.set_xticklabels(REG6, fontsize=8.5)
    ax.set_ylabel(r"rms error of $\Delta V_w$ (%)"); ax.axhline(1, color=INK2, lw=0.6, ls=":")
    ax.set_yticks([0.01, 0.1, 1, 10]); ax.set_yticklabels(["0.01", "0.1", "1", "10"]); ax.yaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc="upper center", ncol=3, fontsize=7.6, frameon=False, bbox_to_anchor=(0.5, 1.25))
    ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True); save(fig, "t_cost")

# ---------------------------------------------------------------- weighting-field maps near the spacer
if "wmap" in which:
    sys.path.insert(0, _REPO + "/analysis/fields")
    import importlib.util
    spec = importlib.util.spec_from_file_location("c3", _REPO + "/analysis/fields/cmp3_lib.py"); c3 = importlib.util.module_from_spec(spec); spec.loader.exec_module(c3)
    fig = plt.figure(figsize=(7.4, 4.0)); gs = fig.add_gridspec(2, 6, height_ratios=[1.15, 1], hspace=0.62, wspace=0.12)
    for j, c in enumerate(ORDER):
        P_ = c3.paths(c); ref = c3.quantities(c3.load(P_["ref"])); R_ = c3.load(P_["ref"])
        x, z = R_["x"], R_["z"]; iz = int(np.abs(z - 2.25).argmin()); ix = int(np.abs(x).argmin())
        dV = ref["dVw"]; rel = 100 * (dV - dV[:, [iz]]) / dV[ix, iz]
        act = R_["act"][:, int(np.abs(R_["y"]).argmin()), :]
        rel = np.where(act, rel, np.nan)
        ax = fig.add_subplot(gs[0, j])
        im = ax.pcolormesh(x, z, rel.T, cmap="RdBu_r", vmin=-8, vmax=8, shading="auto", rasterized=True)
        n, w, g = LAY[c]
        for e in (-w / 2, w / 2): ax.axvline(e, color=INK2, lw=0.4, ls=":")
        ax.set_xlim(-2.5, 2.5); ax.set_ylim(-5, 5); ax.set_aspect("equal")
        ax.set_title(f"{c}  ($g$ = {g:g})", fontsize=8, pad=2); ax.tick_params(labelsize=6.5)
        if j: ax.set_yticklabels([])
        else: ax.set_ylabel("$z$ (cm)", fontsize=8)
        ax.set_xlabel("$x$ (cm)", fontsize=7.5)
        ax2 = fig.add_subplot(gs[1, j])
        zz = z[z >= 0]
        for sn, key, col, ls in (("Elmer", "ref", CE, "-"), ("neBEM", "neBEM aligned", CN, "--"), ("ParaPlate", "ParaPlate", CP, "-")):
            q = c3.quantities(c3.load(P_[key]))["dVw"]
            ax2.plot(zz, q[ix, z >= 0] / dV[ix, iz], color=col, ls=ls, lw=1.2, label=sn)
        ax2.axvspan(0, 0.55, color="#9A9A9A", lw=0); ax2.set_xlim(0, 5); ax2.set_ylim(0.6, 1.08)
        ax2.tick_params(labelsize=6.5); ax2.grid(color=GRID, lw=0.5)
        if j: ax2.set_yticklabels([])
        else: ax2.set_ylabel(r"$\Delta V_w(z)/\Delta V_w^\mathrm{2D}$", fontsize=8)
        ax2.set_xlabel("$z$ (cm), $x$ = 0", fontsize=7.5)
    cax = fig.add_axes([0.915, 0.56, 0.01, 0.3]); cb = fig.colorbar(im, cax=cax); cb.set_label("% of plateau", fontsize=7); cb.ax.tick_params(labelsize=6.5)
    h, l = ax2.get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=3, fontsize=8, frameon=False, bbox_to_anchor=(0.5, -0.04))
    fig.text(0.5, 0.97, r"(a) Elmer: $\Delta V_w(x,z)-\Delta V_w(x,z{=}2.25)$ of the central strip", ha="center", fontsize=9)
    fig.text(0.5, 0.455, r"(b) $\Delta V_w$ along the strip centre $x=0$, from the spacer (grey) to the frame", ha="center", fontsize=9)
    fig.subplots_adjust(right=0.9, bottom=0.14); save(fig, "t_wmap")

# ---------------------------------------------------------------- average currents, full page
if "avg2" in which:
    import os as _o; _o.chdir(_REPO + "/analysis/signals")
    from load import load as _load
    A = _load(); E = A["elmer"]; tg = E["tg"]; t2 = tg.reshape(-1, 10).mean(1)
    MS = [("elmer", CE, "-", 1.5), ("nebem2", CN, (0, (3, 2)), 1.3), ("paraplate", CP, "-", 1.2)]
    fig, axs = plt.subplots(3, 6, figsize=(7.4, 4.4), sharex=True)
    for j, c in enumerate(ORDER):
        for i, p in enumerate(["centre", "strip_edge", "gap_centre"]):
            sel = (A["elmer"]["case"] == c) & (A["elmer"]["position"] == p); ax = axs[i, j]
            for m, col, ls, lw in MS:
                I = (-A[m]["wf"][sel, 0, 0, :].mean(0)).reshape(-1, 10).mean(1)
                In = (-A[m]["wf"][sel, 2, 0, :].mean(0)).reshape(-1, 10).mean(1)
                ax.plot(t2, I, color=col, ls=ls, lw=lw)
                ax.plot(t2, In, color=col, ls=ls, lw=lw * 0.8, alpha=0.95, marker="." , ms=2.0, markevery=6)
            ax.axhline(0, color=INK2, lw=0.4); ax.set_xlim(8, 25)
            ax.tick_params(labelsize=6.5); ax.grid(color=GRID, lw=0.4)
            if i == 0: ax.set_title(f"{c} ($g$ = {LAY[c][2]:g})", fontsize=8, pad=2)
            if j == 0: ax.set_ylabel({"centre": "centre", "strip_edge": "strip edge", "gap_centre": "gap centre"}[p] + "\n" + r"$\langle i_e\rangle$ (fC/ns)", fontsize=7.5)
            if i == 2: ax.set_xlabel("$t$ (ns)", fontsize=7.5)
    h = [Line2D([], [], color=col, ls=ls, lw=lw) for _, col, ls, lw in MS] + \
        [Line2D([], [], color=INK, lw=1.4), Line2D([], [], color=INK, lw=1.0, marker=".", ms=4)]
    fig.legend(h, ["Elmer", "neBEM", "ParaPlate", "hit strip", "right neighbour (dots)"], loc="lower center", ncol=5, fontsize=8, frameon=False, bbox_to_anchor=(0.5, -0.03))
    fig.subplots_adjust(hspace=0.12, wspace=0.32, bottom=0.12); save(fig, "t_avg")

# ---------------------------------------------------------------- NINO: ToT vs charge, all six layouts
if "nino2" in which:
    import os as _o; _o.chdir(_REPO + "/analysis/signals")
    from load import load as _load
    from scipy.signal import fftconvolve
    A = _load(); E = A["elmer"]; tg = E["tg"]; dt = tg[1] - tg[0]
    TAU = 0.5; tt = np.arange(0, 15 * TAU, dt); hh = (tt / TAU) ** 2 * np.exp(-tt / TAU); hh = hh / (hh.max() / dt)
    LC = dict(zip(ORDER, ["#1A1A5E", "#257DE0", "#00A3A3", "#1E7B4A", "#F2A600", "#B03A2E"]))
    fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.55), gridspec_kw={"width_ratios": [1.3, 1]})
    sel = np.where((E["case"] == "V04") & (E["position"] == "centre"))[0]
    I = -E["wf"][sel, 0, 0, :].astype(float); S = fftconvolve(I, hh[None, :], axes=1)[:, :I.shape[1]]
    Q = I.sum(1) * dt; thr = 0.1 * np.median(S.max(1)); i = int(np.argsort(Q)[len(Q) // 2 + 8])
    ax = axs[0]
    ax.plot(tg, I[i], color=INK2, lw=1.0, label=r"induced current $i(t)$ (fC/ns)")
    ax.plot(tg, S[i], color=XBLUE, lw=1.8, label=r"NINO amplifier output (fC)")
    ax.axhline(thr, color="#B03A2E", lw=1.0, ls="--"); ax.text(27.6, thr * 1.25, "threshold", color="#B03A2E", fontsize=8, ha="right")
    ab = np.where(S[i] >= thr)[0]; t1, t2_ = tg[ab[0]], tg[ab[-1]]
    ax.annotate("", (t1, thr * 0.55), (t2_, thr * 0.55), arrowprops=dict(arrowstyle="<->", color=NAVY, lw=1.2))
    ax.text((t1 + t2_) / 2, thr * 0.25, "ToT", ha="center", va="top", color=NAVY, fontsize=8.3)
    ax.plot([t1], [thr], marker="o", ms=5, color="#B03A2E"); ax.text(t1 - 0.4, thr * 1.6, r"$t_\mathrm{LE}$", ha="right", color="#B03A2E", fontsize=9)
    ax.set_xlim(8, 28); ax.set_ylim(-0.13, None); ax.set_xlabel(r"$t$ (ns)"); ax.set_ylabel("fC/ns  (current), fC  (output)", fontsize=8.5)
    ax.legend(loc="upper left", frameon=False, fontsize=7.2, handlelength=1.4); ax.set_title("(a) one event, V04 strip centre", fontsize=9)
    ax = axs[1]
    for c in ORDER:
        sel = np.where((E["case"] == c) & (E["position"] == "centre"))[0]
        I = -E["wf"][sel, 0, 0, :].astype(float); S = fftconvolve(I, hh[None, :], axes=1)[:, :I.shape[1]]
        Q = I.sum(1) * dt; thr = 0.1 * np.median(S.max(1)); tot = []
        for k in range(len(sel)):
            ab = np.where(S[k] >= thr)[0]; tot.append(tg[ab[-1]] - tg[ab[0]] if len(ab) else np.nan)
        ax.plot(Q, tot, ls="none", marker="o", ms=2.6, mfc="none", mec=LC[c], mew=0.8, label=c)
    ax.set_xscale("log"); ax.set_xlabel(r"induced charge $Q$ (fC)"); ax.set_ylabel("ToT (ns)")
    ax.set_title("(b) ToT vs charge, strip centre", fontsize=9); ax.legend(fontsize=6.8, frameon=False, ncol=2, loc="upper left", handletextpad=0.1, columnspacing=0.6)
    ax.xaxis.set_minor_formatter(NullFormatter())
    for a in axs: a.grid(color=GRID, lw=0.6); a.set_axisbelow(True)
    fig.subplots_adjust(wspace=0.3); save(fig, "t_nino")

# ---------------------------------------------------------------- cluster size, three solvers
if "cluster2" in which:
    C = json.load(open(_REPO + "/analysis/signals/cluster.json"))
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.6), sharey=True)
    for ax, (p, pl) in zip(axs, (("strip_edge", "(a) track at the strip edge"), ("gap_centre", "(b) track at the gap centre"))):
        x = case_axis(ax)
        for m, col, mk, lab, mf, off, ls in (("elmer", CE, "o", "Elmer", CE, -0.1, "-"), ("nebem2", CN, "s", "neBEM", "white", 0.0, "--"), ("paraplate", CP, "D", "ParaPlate", CP, 0.1, "-")):
            y = [C[f"{c}|{p}"][f"{m}_f2_0.05"] for c in ORDER]
            ax.plot(x + off, y, ls=ls, lw=0.9, marker=mk, ms=5, color=col, mfc=mf, mec=col, mew=1.1, label=lab)
        ax.set_title(pl, fontsize=9); ax.set_ylim(0, 1.05); ax.set_xlabel("layout,  gap $g$ (cm)", fontsize=8.5)
        ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
    axs[0].set_ylabel("fraction of 2-strip clusters"); axs[0].legend(loc="lower left", fontsize=7.8, frameon=False)
    axs[1].text(0.03, 0.05, "Elmer and neBEM overlap\n(points offset sideways)", transform=axs[1].transAxes, fontsize=7.5, color=INK2)
    fig.subplots_adjust(wspace=0.08); save(fig, "t_cluster")

# ---------------------------------------------------------------- position: residuals and ratio to Elmer
if "position2" in which:
    P = json.load(open(_REPO + "/analysis/signals/nino.json"))["position"]
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.85))
    pch = np.array([P[c]["pitch_cm"] for c in ORDER]) * 10; o = np.argsort(pch); pp = pch[o]
    ax = axs[0]
    ax.plot(pp, pp / np.sqrt(12), color=INK2, lw=1.0, ls=":", label=r"$p/\sqrt{12}$")
    for m, col, nmx, mk, off in (("elmer", CE, "Elmer", "o", -0.35), ("nebem2", CN, "neBEM", "s", 0.0), ("paraplate", CP, "ParaPlate", "D", 0.35)):
        yq = np.array([10 * P[c][m]["rms_q"] for c in ORDER])[o]; yt = np.array([10 * P[c][m]["rms_tot"] for c in ORDER])[o]
        ax.plot(pp + off, yq, color=col, lw=1.0, ls="-", marker=mk, ms=4.3, mfc="white", mec=col, mew=1.1, label=f"{nmx}, unshaped")
        ax.plot(pp + off, yt, color=col, lw=1.0, ls="--", marker=mk, ms=3.8, mfc=col, mec=col, label=f"{nmx}, NINO")
    ax.set_xlabel("strip pitch $p$ (mm)"); ax.set_ylabel(r"rms residual $x_\mathrm{rec}-x_0$ (mm)")
    ax.set_title("(a) centroid resolution, all six layouts", fontsize=9)
    ax.legend(loc="upper left", fontsize=6.8, frameon=False, ncol=2, columnspacing=0.6); ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.set_xlim(8, 33); ax.set_ylim(0, 10.5)
    ax = axs[1]
    for m, col, nmx, mk in (("nebem2", CN, "neBEM", "s"), ("paraplate", CP, "ParaPlate", "D")):
        rq = np.array([P[c][m]["rms_q"] / P[c]["elmer"]["rms_q"] for c in ORDER]); rt = np.array([P[c][m]["rms_tot"] / P[c]["elmer"]["rms_tot"] for c in ORDER])
        x = case_axis(ax)
        ax.plot(x - 0.08, rq, color=col, ls="-", lw=1.0, marker=mk, ms=4.5, mfc="white", mec=col, mew=1.1, label=f"{nmx}, unshaped")
        ax.plot(x + 0.08, rt, color=col, ls="--", lw=1.0, marker=mk, ms=4.0, mfc=col, mec=col, label=f"{nmx}, NINO")
    ax.axhline(1, color=CE, lw=1.0); ax.text(5.4, 1.03, "Elmer", ha="right", fontsize=7.5)
    ax.set_ylabel("residual / Elmer residual"); ax.set_xlabel("layout,  gap $g$ (cm)", fontsize=8.5)
    ax.set_title("(b) solver effect on the resolution", fontsize=9); ax.set_ylim(0.8, 2.2)
    ax.legend(loc="upper left", fontsize=6.8, frameon=False, ncol=2); ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
    fig.subplots_adjust(wspace=0.3); save(fig, "t_position")

LC6 = dict(zip(ORDER, ["#1A1A5E", "#257DE0", "#00A3A3", "#1E7B4A", "#C98A00", "#B03A2E"]))
LM6 = dict(zip(ORDER, ["o", "s", "D", "^", "v", "P"]))
POS3 = [("centre", "centre"), ("strip_edge", "strip edge"), ("gap_centre", "gap centre")]

if "gap" in which:
    MD = _REPO + "/analysis/gapmodel/"
    V_ = json.load(open(MD + "val2d.json")); GP = json.load(open(MD + "gapphi.json"))
    # (1) profiles for three layouts
    fig, axs = plt.subplots(1, 3, figsize=(7.4, 2.5), sharey=True)
    for ax, c in zip(axs, ["V01", "V02", "V07"]):
        xs = np.array(V_[c]["xs"]); e3 = np.array(V_[c]["3d_Elmer"]); p3 = np.array(V_[c]["3d_ParaPlate"]); pc = np.array(GP[c]["sag"]["prof"])
        n, w, g = LAY[c]; pl = np.interp(0, xs, e3); m = xs >= -0.05
        for k in range(4):
            x0 = k * (w + g) - w / 2; ax.axvspan(max(x0, 0), x0 + w, color="#EDEDF5", lw=0, zorder=0)
        ax.plot(xs[m], e3[m] / pl, color=CE, lw=1.6, label="Elmer")
        ax.plot(xs[m], p3[m] / pl, color=CP, lw=1.5, label="ParaPlate")
        ax.plot(xs[m], pc[m] / pl, color=CPC, lw=1.3, ls="--", label="ParaPlate + gap correction")
        ax.set_xlim(0, 4.5); ax.set_ylim(-0.02, 1.08); ax.set_xlabel("$x$ (cm)")
        ax.set_title(f"{c}: $w$ = {w:g} cm, $g$ = {g:g} cm", fontsize=9); ax.grid(color=GRID, lw=0.5)
    axs[0].set_ylabel(r"$\Delta V_w$ / plateau"); axs[0].legend(loc="lower left", fontsize=7.5, frameon=False)
    fig.subplots_adjust(wspace=0.08); save(fig, "t_gap1")
    # (2) gap potential and errors
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.7))
    ax = axs[0]; s = np.linspace(0, 1, 201)
    ax.plot(s, np.arccos(2 * s - 1) / np.pi, color=INK2, ls="--", lw=1.0, label=r"coplanar half-planes")
    ax.plot(s, 1 - s, color=INK2, ls=":", lw=1.0, label="linear")
    ax.plot(s, 0 * s, color=CP, lw=1.6, label="ParaPlate (gap at 0 V)")
    for c in ORDER: ax.plot(GP[c]["s"], GP[c]["phi"], color=LC6[c], lw=1.1, label=f"{c} ($g$ = {LAY[c][2]:g})")
    ax.set_xlim(0, 1); ax.set_ylim(-0.03, 1.02); ax.set_xlabel(r"position across the gap $s$"); ax.set_ylabel(r"$\varphi_\mathrm{gap}(s)$")
    ax.set_title("(a) potential in the gap (2D FEM)", fontsize=9); ax.legend(fontsize=6.6, frameon=False, loc="upper right", ncol=1)
    ax.grid(color=GRID, lw=0.5)
    ax = axs[1]
    kinds = [("none", "ParaPlate", CP), ("linear", "+ linear gap", "#F2C38A"), ("sag", "+ model gap (used)", CPC), ("fem", r"+ exact $\varphi_\mathrm{gap}$", CE)]
    xb = np.arange(6); bw = 0.2
    for i, (k, lab_, col) in enumerate(kinds):
        ax.bar(xb + (i - 1.5) * bw, [100 * GP[c][k]["rms3"] for c in ORDER], bw, color=col, label=lab_)
    ax.set_yscale("log"); ax.set_ylim(0.05, 40); ax.set_xticks(xb); ax.set_xticklabels([f"{c}\n{LAY[c][2]:g}" for c in ORDER], fontsize=8)
    ax.set_yticks([0.1, 1, 10]); ax.set_yticklabels(["0.1", "1", "10"]); ax.yaxis.set_minor_formatter(NullFormatter())
    for xb_ in (2.5, 3.5, 4.5): ax.axvline(xb_, color=GRID, lw=0.8)
    ax.set_ylabel("rms error vs Elmer (%)"); ax.set_xlabel("layout,  gap $g$ (cm)", fontsize=8.5)
    ax.set_title("(b) error along the strips", fontsize=9); ax.legend(fontsize=6.8, ncol=2, frameon=False, loc="upper left")
    fig.subplots_adjust(wspace=0.3); save(fig, "t_gap2")

if "avg3" in which:
    import os as _o; _o.chdir(_REPO + "/analysis/signals")
    from load import load as _load
    A = _load(); tg = A["elmer"]["tg"]; t2 = tg.reshape(-1, 10).mean(1)
    MS = [("elmer", CE, "-", 1.6), ("nebem2", CN, (0, (3, 2)), 1.4), ("paraplate", CP, "-", 1.3)]
    for k_strip, name, lab in ((0, "t_avg_hit", "hit strip"), (2, "t_avg_nb", "right neighbour")):
        fig, axs = plt.subplots(3, 6, figsize=(7.4, 4.1), sharex=True, sharey="row")
        for j, c in enumerate(ORDER):
            for i, p in enumerate(["centre", "strip_edge", "gap_centre"]):
                sel = (A["elmer"]["case"] == c) & (A["elmer"]["position"] == p); ax = axs[i, j]
                for m, col, ls, lw in MS:
                    I = (-A[m]["wf"][sel, k_strip, 0, :].mean(0)).reshape(-1, 10).mean(1)
                    ax.plot(t2, I, color=col, ls=ls, lw=lw)
                ax.axhline(0, color=INK2, lw=0.4); ax.set_xlim(8, 25); ax.tick_params(labelsize=6.5); ax.grid(color=GRID, lw=0.4)
                if i == 0: ax.set_title(f"{c} ($g$ = {LAY[c][2]:g})", fontsize=8, pad=2)
                if j == 0: ax.set_ylabel({"centre": "centre", "strip_edge": "strip edge", "gap_centre": "gap centre"}[p] + "\n" + r"$\langle i_e\rangle$ (fC/ns)", fontsize=7.5)
                if i == 2: ax.set_xlabel("$t$ (ns)", fontsize=7.5)
        h = [Line2D([], [], color=col, ls=ls, lw=lw) for _, col, ls, lw in MS]
        fig.legend(h, ["Elmer", "neBEM (dashed, on top of Elmer)", "ParaPlate"], loc="lower center", ncol=3, fontsize=8, frameon=False, bbox_to_anchor=(0.5, -0.03))
        fig.subplots_adjust(hspace=0.12, wspace=0.12, bottom=0.13); save(fig, name)

if "nino3" in which:
    import os as _o; _o.chdir(_REPO + "/analysis/signals")
    from load import load as _load
    from scipy.signal import fftconvolve
    A = _load(); E = A["elmer"]; tg = E["tg"]; dt = tg[1] - tg[0]
    TAU = 0.5; tt = np.arange(0, 15 * TAU, dt); hh = (tt / TAU) ** 2 * np.exp(-tt / TAU); hh = hh / (hh.max() / dt)
    fig, axs = plt.subplots(2, 3, figsize=(5.0, 3.2), sharex=True, sharey=True)
    for ax, c in zip(axs.flat, ORDER):
        for p, col, mk in (("centre", CE, "o"), ("strip_edge", XBLUE, "^"), ("gap_centre", "#B03A2E", "s")):
            sel = np.where((E["case"] == c) & (E["position"] == p))[0]
            cen = np.where((E["case"] == c) & (E["position"] == "centre"))[0]
            Sc = fftconvolve(-E["wf"][cen, 0, 0, :].astype(float), hh[None, :], axes=1)[:, :len(tg)]; thr = 0.1 * np.median(Sc.max(1))
            I = -E["wf"][sel, 0, 0, :].astype(float); S = fftconvolve(I, hh[None, :], axes=1)[:, :len(tg)]
            Q = I.sum(1) * dt; tot = []
            for k in range(len(sel)):
                ab = np.where(S[k] >= thr)[0]; tot.append(tg[ab[-1]] - tg[ab[0]] if len(ab) else np.nan)
            ax.plot(Q, tot, ls="none", marker=mk, ms=2.4, mfc="none", mec=col, mew=0.7, label={"centre": "centre", "strip_edge": "strip edge", "gap_centre": "gap centre"}[p])
        ax.set_xscale("log"); ax.set_title(f"{c} ($g$ = {LAY[c][2]:g})", fontsize=8, pad=2); ax.grid(color=GRID, lw=0.4)
        ax.tick_params(labelsize=7); ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_xticks([0.1, 1, 10]); ax.set_xticklabels(["0.1", "1", "10"])
    for a in axs[1]: a.set_xlabel("hit-strip charge $Q$ (fC)", fontsize=8)
    for a in axs[:, 0]: a.set_ylabel("ToT (ns)", fontsize=8)
    axs[0, 0].legend(fontsize=6.5, frameon=False, loc="upper left", handletextpad=0.1)
    fig.subplots_adjust(hspace=0.25, wspace=0.08); save(fig, "t_nino_tot")
    # single-event panel only
    sel = np.where((E["case"] == "V04") & (E["position"] == "centre"))[0]
    I = -E["wf"][sel, 0, 0, :].astype(float); S = fftconvolve(I, hh[None, :], axes=1)[:, :len(tg)]
    Q = I.sum(1) * dt; thr = 0.1 * np.median(S.max(1)); i = int(np.argsort(Q)[len(Q) // 2 + 8])
    fig, ax = plt.subplots(figsize=(3.4, 2.6))
    ax.plot(tg, I[i], color=INK2, lw=1.0, label=r"induced current $i(t)$")
    ax.plot(tg, S[i], color=XBLUE, lw=1.8, label=r"NINO amplifier output")
    ax.axhline(thr, color="#B03A2E", lw=1.0, ls="--"); ax.text(27.6, thr * 1.3, "threshold", color="#B03A2E", fontsize=8, ha="right")
    ab = np.where(S[i] >= thr)[0]; t1, t2_ = tg[ab[0]], tg[ab[-1]]
    ax.annotate("", (t1, thr * 0.55), (t2_, thr * 0.55), arrowprops=dict(arrowstyle="<->", color=NAVY, lw=1.2))
    ax.text((t1 + t2_) / 2, thr * 0.25, "ToT", ha="center", va="top", color=NAVY, fontsize=8.5)
    ax.plot([t1], [thr], marker="o", ms=5, color="#B03A2E"); ax.text(t1 - 0.4, thr * 1.6, r"$t_\mathrm{LE}$", ha="right", color="#B03A2E", fontsize=9)
    ax.set_xlim(8, 28); ax.set_ylim(-0.13, None); ax.set_xlabel("$t$ (ns)"); ax.set_ylabel("fC/ns (current), fC (output)", fontsize=8.5)
    ax.legend(loc="upper left", frameon=False, fontsize=7.2); ax.set_title("one event, V04 strip centre", fontsize=9); ax.grid(color=GRID, lw=0.5)
    save(fig, "t_nino_ev")

if "sigt4" in which:
    T = json.load(open(_REPO + "/analysis/signals/nino.json"))["timing"]
    fig, axs = plt.subplots(2, 2, figsize=(6.6, 3.9), sharex=True, sharey="row")
    x = np.arange(3)
    for i, (corr, rl) in enumerate((("sig", "no time-walk correction"), ("sigwc", "after time-walk correction"))):
        for j, (fe, fl) in enumerate((("raw", "unshaped current"), ("nino", "NINO-shaped"))):
            ax = axs[i, j]
            for k, c in enumerate(ORDER):
                y = [T[f"{c}|{p}"][f"{fe}_elmer_{corr}"] for p, _ in POS3]
                ax.plot(x + (k - 2.5) * 0.11, y, ls="none", color=LC6[c], marker=LM6[c], ms=5.2, label=f"{c} ($g$ = {LAY[c][2]:g})")
            for xb in (0.5, 1.5): ax.axvline(xb, color=GRID, lw=0.8)
            ax.set_title(f"{fl}, {rl}" + (r" ($\ln Q$)" if (corr == "sigwc" and fe == "raw") else (" (ToT)" if corr == "sigwc" else "")), fontsize=8.8)
            ax.grid(axis="y", color=GRID, lw=0.5); ax.set_xticks(x); ax.set_xticklabels([l for _, l in POS3]); ax.set_xlim(-0.5, 2.5)
            if j == 0: ax.set_ylabel(r"$\sigma_t$ (ns)")
    axs[0, 0].set_ylim(1.35, 2.2); axs[1, 0].set_ylim(0.6, 1.5)
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, -0.01), fontsize=7.8, frameon=False, ncol=6, columnspacing=0.8, handletextpad=0.3)
    fig.subplots_adjust(hspace=0.3, wspace=0.08, bottom=0.17); save(fig, "t_sigt4")

if "tsolver" in which:
    T = json.load(open(_REPO + "/analysis/signals/nino.json"))["timing"]
    fig, axs = plt.subplots(2, 2, figsize=(6.6, 3.9), sharex=True)
    x = np.arange(3)
    for i, (m, ml) in enumerate((("nebem2", "neBEM"), ("paraplate", "ParaPlate"))):
        for k, c in enumerate(ORDER):
            ds = [1000 * (T[f"{c}|{p}"][f"nino_{m}_sigwc"] - T[f"{c}|{p}"]["nino_elmer_sigwc"]) for p, _ in POS3]
            dt_ = [T[f"{c}|{p}"][f"nino_{m}_dt"] * (1000 if m == "nebem2" else 1) for p, _ in POS3]
            xo = x + (k - 2.5) * 0.11
            axs[i, 0].plot(xo, ds, ls="none", color=LC6[c], marker=LM6[c], ms=5.2, label=f"{c} ($g$ = {LAY[c][2]:g})")
            axs[i, 1].plot(xo, dt_, ls="none", color=LC6[c], marker=LM6[c], ms=5.2)
        axs[i, 0].set_ylabel(f"{ml}: " + r"$\sigma_t-\sigma_t^\mathrm{E}$ (ps)", fontsize=8.8)
        axs[i, 1].set_ylabel(f"{ml}: " + r"$t-t^\mathrm{E}$ " + ("(ps)" if m == "nebem2" else "(ns)"), fontsize=8.8)
        for a in axs[i]:
            a.axhline(0, color=INK2, lw=0.6); a.grid(axis="y", color=GRID, lw=0.5); a.set_xlim(-0.5, 2.5)
            for xb in (0.5, 1.5): a.axvline(xb, color=GRID, lw=0.8)
    axs[0, 0].set_title("(a) change of the time resolution\n(NINO, after time-walk correction)", fontsize=8.8)
    axs[0, 1].set_title("(b) shift of the median time\n(NINO, leading edge)", fontsize=8.8)
    axs[0, 0].set_ylim(-20, 20); axs[0, 1].set_ylim(-100, 100)
    for a in axs[1]: a.set_xticks(x); a.set_xticklabels([l for _, l in POS3])
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, -0.01), fontsize=7.8, frameon=False, ncol=6, columnspacing=0.8, handletextpad=0.3)
    fig.subplots_adjust(hspace=0.15, wspace=0.35, bottom=0.17); save(fig, "t_tsolver")

if "shift2" in which:
    T = json.load(open(_REPO + "/analysis/signals/nino.json"))["timing"]
    ch = json.load(open(_REPO + "/analysis/signals/charge.json"))
    PM = {"centre": "o", "strip_edge": "^", "gap_centre": "s"}
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9), sharey=True)
    d = np.linspace(0, 0.82, 200)
    for ax, key, tl in ((axs[0], "nino_paraplate_dt", "(a) NINO, leading-edge time"), (axs[1], "nino_paraplate_dt_wc", "(b) after ToT time-walk correction")):
        ax.plot(100 * d, -np.log1p(-d) / 0.554, color=INK2, lw=1.1, ls="--", label=r"$-\ln(1+\delta)/(\alpha_\mathrm{eff}v_e)$")
        for c in ORDER:
            for p, pl in POS3:
                xx = -ch[f"{c}|{p}"]["paraplate"]["dqh_med"]; yy = T[f"{c}|{p}"][key]
                ax.plot(xx, yy, ls="none", marker=PM[p], ms=5.5, mfc=LC6[c], mec=LC6[c])
                if key.endswith("_wc") and T[f"{c}|{p}"]["nino_paraplate_eff"] < 0.7:
                    ax.annotate(f"eff. {T[f'{c}|{p}']['nino_paraplate_eff']:.2f}", (xx, yy), (xx - 18, yy + 0.5), fontsize=7, color=NAVY, arrowprops=dict(arrowstyle="-", color=NAVY, lw=0.6))
        ax.axhline(0, color=INK2, lw=0.6); ax.set_xlim(-3, 85); ax.set_ylim(-0.3, 3.4)
        ax.set_xlabel(r"ParaPlate charge deficit $-\delta Q$ (%)", fontsize=9)
        ax.set_title(tl, fontsize=9); ax.grid(color=GRID, lw=0.5)
    axs[0].set_ylabel(r"$t_\mathrm{ParaPlate}-t_\mathrm{Elmer}$ (ns)")
    h = [Line2D([], [], ls="none", marker=PM[p], ms=5.5, mfc=INK2, mec=INK2) for p, _ in POS3] + \
        [Line2D([], [], ls="none", marker="o", ms=5.5, mfc=LC6[c], mec=LC6[c]) for c in ORDER] + [Line2D([], [], color=INK2, ls="--")]
    l = [pl for _, pl in POS3] + [f"{c} ($g$={LAY[c][2]:g})" for c in ORDER] + [r"$-\ln(1+\delta)/(\alpha_\mathrm{eff}v_e)$"]
    fig.legend(h, l, loc="center left", bbox_to_anchor=(0.985, 0.5), fontsize=7.3, frameon=False)
    fig.subplots_adjust(wspace=0.06); save(fig, "t_shift2")

if "costheat2" in which:
    M_ = np.array([[np.nanmedian([err(sn, c, rg) for c in ORDER]) for rg in REG6] for sn in SORD])
    from matplotlib.colors import LogNorm
    fig, ax = plt.subplots(figsize=(7.2, 2.9))
    im = ax.imshow(M_, cmap="Blues", norm=LogNorm(0.01, 40), aspect="auto")
    for i in range(len(SORD)):
        for j in range(len(REG6)):
            v = M_[i, j]; ax.text(j, i, f"{v:.2f}" if v < 10 else f"{v:.0f}", ha="center", va="center", fontsize=11, color="white" if v > 2 else INK)
    ax.set_xticks(range(6)); ax.set_xticklabels(REG6, fontsize=9.5)
    CL = {"Elmer s=1.4": "1.5 min", "Elmer prod": "20 min", "neBEM aligned": "42–233 min", "ParaPlate": "1 min", "ParaPlate + gap model": "1 min"}
    ax.set_yticks(range(len(SORD))); ax.set_yticklabels([f"{SLAB[s]}\n({CL[s]} per strip)" for s in SORD], fontsize=9)
    for t, s_ in zip(ax.get_yticklabels(), SORD): t.set_color(SCOL[s_] if s_ != "Elmer s=1.4" else "#5F6170")
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.015); cb.set_label("median rms error of $\\Delta V_w$ (%)", fontsize=9)
    ax.tick_params(length=0); save(fig, "t_costheat2")

if "nino4" in which:
    import os as _o; _o.chdir(_REPO + "/analysis/signals")
    from load import load as _load
    from scipy.signal import fftconvolve
    A = _load(); E = A["elmer"]; tg = E["tg"]; dt = tg[1] - tg[0]
    TAU = 0.5; tt = np.arange(0, 15 * TAU, dt); hh = (tt / TAU) ** 2 * np.exp(-tt / TAU); hh = hh / (hh.max() / dt)
    PC = {"centre": CE, "strip_edge": XBLUE, "gap_centre": "#B03A2E"}
    fig, axs = plt.subplots(2, 3, figsize=(5.0, 3.2), sharex=True, sharey=True)
    for ax, c in zip(axs.flat, ORDER):
        cen = np.where((E["case"] == c) & (E["position"] == "centre"))[0]
        Sc = fftconvolve(-E["wf"][cen, 0, 0, :].astype(float), hh[None, :], axes=1)[:, :len(tg)]; thr = 0.1 * np.median(Sc.max(1))
        for p, pl in POS3:
            sel = np.where((E["case"] == c) & (E["position"] == p))[0]
            I = -E["wf"][sel, 0, 0, :].astype(float); S = fftconvolve(I, hh[None, :], axes=1)[:, :len(tg)]
            Q = I.sum(1) * dt; tot = np.full(len(sel), np.nan)
            for k in range(len(sel)):
                ab = np.where(S[k] >= thr)[0]
                if len(ab): tot[k] = tg[ab[-1]] - tg[ab[0]]
            ok = np.isfinite(tot) & (Q > 0); lq = np.log10(Q[ok]); tv = tot[ok]
            b = np.quantile(lq, np.linspace(0, 1, 9)); xm, md, lo, hi = [], [], [], []
            for a0, a1 in zip(b[:-1], b[1:]):
                m = (lq >= a0) & (lq <= a1)
                if m.sum() >= 4: xm.append(10 ** np.median(lq[m])); md.append(np.median(tv[m])); lo.append(np.quantile(tv[m], .16)); hi.append(np.quantile(tv[m], .84))
            ax.fill_between(xm, lo, hi, color=PC[p], alpha=0.18, lw=0)
            ax.plot(xm, md, color=PC[p], lw=1.4, marker="o", ms=2.5, label=f"{pl} ({ok.sum()} ev.)" if c == ORDER[0] else None)
        ax.set_xscale("log"); ax.set_title(f"{c} ($g$ = {LAY[c][2]:g})", fontsize=8, pad=2); ax.grid(color=GRID, lw=0.4)
        ax.tick_params(labelsize=7); ax.xaxis.set_minor_formatter(NullFormatter()); ax.set_xticks([0.1, 1, 10]); ax.set_xticklabels(["0.1", "1", "10"])
    for a in axs[1]: a.set_xlabel("hit-strip charge $Q$ (fC)", fontsize=8)
    for a in axs[:, 0]: a.set_ylabel("ToT (ns)", fontsize=8)
    h = [Line2D([], [], color=PC[p], lw=1.4) for p, _ in POS3]
    fig.legend(h, [l for _, l in POS3], loc="lower center", ncol=3, fontsize=7.5, frameon=False, bbox_to_anchor=(0.5, -0.04))
    fig.subplots_adjust(hspace=0.25, wspace=0.08, bottom=0.17); save(fig, "t_nino_tot2")

# ---------------------------------------------------------------- drift field: map and profiles of the three solvers near spacer and frame
if "drift3" in which:
    sys.path.insert(0, _REPO + "/solvers/common"); from stripio import Map
    from scipy.interpolate import RegularGridInterpolator as RGI
    U = DATA + "/"; P_ = U + "study/cases/"
    F = {"Elmer": U + "elmer_conv/conv_elmer/hGas_0.05/Elmer_hGas0.05_drift_field_XYZ.dat",
         "neBEM": P_ + "nebem_v2/drift/aligned_nohc_cell/solve_e0.24/neBEM_drift_field_XYZ.dat",
         "ParaPlate": P_ + "paraplate/case_V01/ParaPlate_drift_field_XYZ.dat"}
    ST = {"Elmer": dict(color=CE, ls="-", lw=2.2), "neBEM": dict(color=CN, ls="--", lw=1.9, dashes=(4, 2)), "ParaPlate": dict(color=CP, ls="-", lw=1.9)}
    Mp = {k: Map(v) for k, v in F.items()}
    fig = plt.figure(figsize=(7.6, 3.05)); fig.subplots_adjust(wspace=0.1)
    gs0 = fig.add_gridspec(1, 2, width_ratios=[1.25, 2], wspace=0.36, left=0.05, right=0.99); gs = None
    gsl = gs0[0].subgridspec(1, 1); gsr = gs0[1].subgridspec(2, 2, height_ratios=[1.7, 1], wspace=0.08, hspace=0.08)
    _unused = fig.add_gridspec(2, 3, width_ratios=[1.2, 1, 1], height_ratios=[1.7, 1], wspace=0.1, hspace=0.08, left=0.05, right=0.99)
    # (a) Elmer map
    m = Mp["Elmer"]; E = -m.Fy / 1e3; iy = len(m.y) // 2
    ax = fig.add_subplot(gsl[0, 0])
    im = ax.pcolormesh(m.x, m.z, E[:, iy, :].T, cmap="viridis", vmin=36, vmax=42.2, shading="auto", rasterized=True)
    ax.contour(m.x, m.z, E[:, iy, :].T, levels=[40, 41.5], colors="white", linewidths=0.6)
    ax.plot([0, 0], [0.55, 4.5], color="white", lw=1.0, ls=":")
    ax.set_aspect("equal"); ax.set_xlabel("$x$ (cm)"); ax.set_ylabel("$z$ (cm)", labelpad=1)
    ax.set_title(r"(a) Elmer, $|E_y|$ at mid-gap", fontsize=9)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03); cb.set_label("kV/cm", fontsize=8.5)
    ax.text(-0.75, 0, "spacer", ha="right", va="center", color="white", fontsize=7.5); ax.text(0, -4.85, "frame", ha="center", va="bottom", color="white", fontsize=7.5)
    # (b),(c) profiles along z at x = 0
    win = [(0.55, 1.6, "(b) next to the spacer"), (3.4, 4.5, "(c) next to the frame")]
    for j, (z0, z1, tt) in enumerate(win):
        a1 = fig.add_subplot(gsr[0, j]); a2 = fig.add_subplot(gsr[1, j], sharex=a1)
        zs = np.linspace(z0 + 0.005, z1 - 0.005, 300); ref = None
        for k, mm in Mp.items():
            f = RGI((mm.x, mm.z), -mm.Fy[:, len(mm.y) // 2, :] / 1e3); ez = f(np.c_[np.zeros_like(zs), zs])
            if k == "Elmer": ref = ez
            a1.plot(zs, ez, label=k, **ST[k])
            if k == "neBEM": a2.plot(zs, 100 * (ez / ref - 1), **ST[k])
        a1.set_ylim(25, 43.5); a2.set_ylim(-2.5, 4.8); a2.axhline(0, color=INK2, lw=0.6)
        a1.set_title(tt, fontsize=9); plt.setp(a1.get_xticklabels(), visible=False)
        wall = (z0 - 0.05, 0.55) if j == 0 else (4.5, z1 + 0.05)
        for a in (a1, a2):
            a.axvspan(*wall, color="#9A9A9A", lw=0, zorder=3); a.set_xlim(z0 - 0.05, z1 + 0.05) if j == 1 else a.set_xlim(z0 - 0.05, z1)
            a.grid(color=GRID, lw=0.5); a.set_axisbelow(True)
        a1.text(np.mean(wall), 34, "spacer" if j == 0 else "frame", rotation=90, ha="center", va="center", fontsize=7.5, zorder=4)
        a2.set_xlabel("$z$ (cm) at $x$ = 0")
        if j == 0:
            a1.set_ylabel(r"$|E_y|$ (kV/cm)"); a2.set_ylabel("neBEM$-$Elmer\n(%)", fontsize=8.5)
            a1.legend(loc="lower right", frameon=True, framealpha=0.9, edgecolor="none", fontsize=8)
        else:
            plt.setp(a1.get_yticklabels(), visible=False); plt.setp(a2.get_yticklabels(), visible=False)
    save(fig, "t_drift3")

# ======================================================================== statistical uncertainties (an_boot.py: bootstrap, 1 sigma)
BOOT = _REPO + "/analysis/signals/boot.json"
EBK = dict(elinewidth=0.9, capsize=1.8, capthick=0.8)

if "sigt5" in which:
    T = json.load(open(BOOT))["timing"]
    fig, axs = plt.subplots(2, 2, figsize=(6.6, 3.9), sharex=True, sharey="row")
    x = np.arange(3)
    for i, (corr, rl) in enumerate((("sig", "no correction"), ("sigwc", "time-walk corrected"))):
        for j, (fe, fl) in enumerate((("raw", "unshaped"), ("nino", "NINO"))):
            ax = axs[i, j]
            for k, c in enumerate(ORDER):
                v = np.array([T[f"{c}|{p}"][f"{fe}_elmer_{corr}"] for p, _ in POS3])
                ax.errorbar(x + (k - 2.5) * 0.12, v[:, 0], yerr=v[:, 1], ls="none", color=LC6[c], marker=LM6[c], ms=4.6, label=f"{c} ($g$ = {LAY[c][2]:g})", **EBK)
            for xb in (0.5, 1.5): ax.axvline(xb, color=GRID, lw=0.8)
            ax.set_title(f"{fl}, {rl}" + (r" ($\ln Q$)" if (corr == "sigwc" and fe == "raw") else (" (ToT)" if corr == "sigwc" else "")), fontsize=8.8)
            ax.grid(axis="y", color=GRID, lw=0.5); ax.set_xticks(x); ax.set_xticklabels([l for _, l in POS3]); ax.set_xlim(-0.5, 2.5)
            if j == 0: ax.set_ylabel(r"$\sigma_t$ (ns)")
    axs[0, 0].set_ylim(1.15, 2.45); axs[1, 0].set_ylim(0.55, 1.7)
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, -0.01), fontsize=7.8, frameon=False, ncol=6, columnspacing=0.8, handletextpad=0.3)
    fig.subplots_adjust(hspace=0.3, wspace=0.08, bottom=0.17); save(fig, "t_sigt5")

if "tsolver2" in which:
    T = json.load(open(BOOT))["timing"]
    fig, axs = plt.subplots(2, 2, figsize=(6.6, 3.9), sharex=True)
    x = np.arange(3)
    for i, (m, ml) in enumerate((("nebem2", "neBEM"), ("paraplate", "ParaPlate"))):
        for k, c in enumerate(ORDER):
            ds = np.array([T[f"{c}|{p}"][f"nino_{m}_dsigwc"] for p, _ in POS3]) * 1000
            dt_ = np.array([T[f"{c}|{p}"][f"nino_{m}_dt"] for p, _ in POS3]) * (1000 if m == "nebem2" else 1)
            xo = x + (k - 2.5) * 0.12
            axs[i, 0].errorbar(xo, ds[:, 0], yerr=ds[:, 1], ls="none", color=LC6[c], marker=LM6[c], ms=4.6, label=f"{c} ($g$ = {LAY[c][2]:g})", **EBK)
            axs[i, 1].errorbar(xo, dt_[:, 0], yerr=dt_[:, 1], ls="none", color=LC6[c], marker=LM6[c], ms=4.6, **EBK)
        axs[i, 0].set_ylabel(f"{ml}: " + r"$\sigma_t-\sigma_t^\mathrm{E}$ (ps)", fontsize=8.8)
        axs[i, 1].set_ylabel(f"{ml}: " + r"$t-t^\mathrm{E}$ " + ("(ps)" if m == "nebem2" else "(ns)"), fontsize=8.8)
        for a in axs[i]:
            a.axhline(0, color=INK2, lw=0.6); a.grid(axis="y", color=GRID, lw=0.5); a.set_xlim(-0.5, 2.5)
            for xb in (0.5, 1.5): a.axvline(xb, color=GRID, lw=0.8)
    axs[0, 0].set_title("(a) change of the time resolution\n(NINO, after time-walk correction)", fontsize=8.8)
    axs[0, 1].set_title("(b) shift of the median time\n(NINO, leading edge)", fontsize=8.8)
    axs[0, 0].set_ylim(-45, 45); axs[0, 1].set_ylim(-100, 100); axs[1, 0].set_ylim(-320, 320)
    for a in axs[1]: a.set_xticks(x); a.set_xticklabels([l for _, l in POS3])
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, -0.01), fontsize=7.8, frameon=False, ncol=6, columnspacing=0.8, handletextpad=0.3)
    fig.subplots_adjust(hspace=0.15, wspace=0.35, bottom=0.17); save(fig, "t_tsolver2")

if "shift3" in which:
    T = json.load(open(BOOT))["timing"]
    PM = {"centre": "o", "strip_edge": "^", "gap_centre": "s"}
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9), sharey=True)
    d = np.linspace(0, 0.82, 200)
    for ax, key, tl in ((axs[0], "nino_paraplate_dt", "(a) NINO, leading-edge time"), (axs[1], "nino_paraplate_dt_wc", "(b) after ToT time-walk correction")):
        ax.plot(100 * d, -np.log1p(-d) / 0.554, color=INK2, lw=1.1, ls="--")
        for c in ORDER:
            for p, pl in POS3:
                r = T[f"{c}|{p}"]; xx = -r["nino_pp_dq"][0]; yy, ye = r[key]
                ax.errorbar(xx, yy, yerr=ye, xerr=r["nino_pp_dq"][1], ls="none", marker=PM[p], ms=5.0, mfc=LC6[c], mec=LC6[c], color=LC6[c], **EBK)
                if key.endswith("_wc") and r["nino_paraplate_eff"] < 0.7:
                    ax.annotate(f"eff. {r['nino_paraplate_eff']:.2f}", (xx, yy), (xx - 18, yy + 0.5), fontsize=7, color=NAVY, arrowprops=dict(arrowstyle="-", color=NAVY, lw=0.6))
        ax.axhline(0, color=INK2, lw=0.6); ax.set_xlim(-3, 85); ax.set_ylim(-0.3, 3.4)
        ax.set_xlabel(r"ParaPlate charge deficit $-\delta Q$ (%)", fontsize=9)
        ax.set_title(tl, fontsize=9); ax.grid(color=GRID, lw=0.5)
    axs[0].set_ylabel(r"$t_\mathrm{ParaPlate}-t_\mathrm{Elmer}$ (ns)")
    h = [Line2D([], [], ls="none", marker=PM[p], ms=5.5, mfc=INK2, mec=INK2) for p, _ in POS3] + \
        [Line2D([], [], ls="none", marker="o", ms=5.5, mfc=LC6[c], mec=LC6[c]) for c in ORDER] + [Line2D([], [], color=INK2, ls="--")]
    l = [pl for _, pl in POS3] + [f"{c} ($g$={LAY[c][2]:g})" for c in ORDER] + [r"$-\ln(1+\delta Q)/(\alpha_\mathrm{eff}v_e)$"]
    fig.legend(h, l, loc="center left", bbox_to_anchor=(0.985, 0.5), fontsize=7.3, frameon=False)
    fig.subplots_adjust(wspace=0.06); save(fig, "t_shift3")

if "position3" in which:
    P = json.load(open(BOOT))["position"]
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.85))
    pch = np.array([P[c]["pitch_cm"] for c in ORDER]) * 10; o = np.argsort(pch); pp = pch[o]
    ax = axs[0]
    ax.plot(pp, pp / np.sqrt(12), color=INK2, lw=1.0, ls=":", label=r"$p/\sqrt{12}$")
    for m, col, nmx, mk, off in (("elmer", CE, "Elmer", "o", -0.35), ("nebem2", CN, "neBEM", "s", 0.0), ("paraplate", CP, "ParaPlate", "D", 0.35)):
        yq = np.array([P[c][m]["rms_q"] for c in ORDER])[o]; yt = np.array([P[c][m]["rms_tot"] for c in ORDER])[o]
        ax.errorbar(pp + off, yq[:, 0], yerr=yq[:, 1], color=col, lw=1.0, ls="-", marker=mk, ms=4.0, mfc="white", mec=col, mew=1.1, label=f"{nmx}, unshaped", **EBK)
        ax.errorbar(pp + off, yt[:, 0], yerr=yt[:, 1], color=col, lw=1.0, ls="--", marker=mk, ms=3.6, mfc=col, mec=col, label=f"{nmx}, NINO", **EBK)
    ax.set_xlabel("strip pitch $p$ (mm)"); ax.set_ylabel(r"rms residual $x_\mathrm{rec}-x_0$ (mm)")
    ax.set_title("(a) centroid resolution, all six layouts", fontsize=9)
    ax.legend(loc="upper left", fontsize=6.8, frameon=False, ncol=2, columnspacing=0.6); ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.set_xlim(8, 33); ax.set_ylim(0, 10.5)
    ax = axs[1]
    for m, col, nmx, mk in (("nebem2", CN, "neBEM", "s"), ("paraplate", CP, "ParaPlate", "D")):
        rq = np.array([P[c][m]["ratio_q"] for c in ORDER]); rt = np.array([P[c][m]["ratio_tot"] for c in ORDER])
        x = case_axis(ax)
        ax.errorbar(x - 0.08, rq[:, 0], yerr=rq[:, 1], color=col, ls="-", lw=1.0, marker=mk, ms=4.3, mfc="white", mec=col, mew=1.1, label=f"{nmx}, unshaped", **EBK)
        ax.errorbar(x + 0.08, rt[:, 0], yerr=rt[:, 1], color=col, ls="--", lw=1.0, marker=mk, ms=3.8, mfc=col, mec=col, label=f"{nmx}, NINO", **EBK)
    ax.axhline(1, color=CE, lw=1.0); ax.text(5.4, 1.03, "Elmer", ha="right", fontsize=7.5)
    ax.set_ylabel("residual / Elmer residual"); ax.set_xlabel("layout,  gap $g$ (cm)", fontsize=8.5)
    ax.set_title("(b) solver effect on the resolution (paired)", fontsize=9); ax.set_ylim(0.8, 2.25)
    ax.legend(loc="upper left", fontsize=6.8, frameon=False, ncol=2); ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
    fig.subplots_adjust(wspace=0.3); save(fig, "t_position3")

if "cluster3" in which:
    C = json.load(open(BOOT))["cluster"]
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.6), sharey=True)
    for ax, (p, pl) in zip(axs, (("strip_edge", "(a) track at the strip edge"), ("gap_centre", "(b) track at the gap centre"))):
        x = case_axis(ax)
        for m, col, mk, lab, mf, off, ls in (("elmer", CE, "o", "Elmer", CE, -0.1, "-"), ("nebem2", CN, "s", "neBEM", "white", 0.0, "--"), ("paraplate", CP, "D", "ParaPlate", CP, 0.1, "-")):
            y = np.array([C[f"{c}|{p}"][m] for c in ORDER])
            ax.errorbar(x + off, y[:, 0], yerr=y[:, 1], ls=ls, lw=0.9, marker=mk, ms=4.6, color=col, mfc=mf, mec=col, mew=1.1, label=lab, **EBK)
        ax.set_title(pl, fontsize=9); ax.set_ylim(0, 1.05); ax.set_xlabel("layout,  gap $g$ (cm)", fontsize=8.5)
        ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
    axs[0].set_ylabel("fraction of 2-strip clusters"); axs[0].legend(loc="lower left", fontsize=7.8, frameon=False)
    axs[1].text(0.03, 0.05, "Elmer and neBEM overlap\n(points offset sideways)", transform=axs[1].transAxes, fontsize=7.5, color=INK2)
    fig.subplots_adjust(wspace=0.08); save(fig, "t_cluster3")

if "thr" in which:   # threshold scan (an_thr.py)
    T = json.load(open(_REPO + "/analysis/signals/thr.json"))
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 4.6))
    TF = [0.05, 0.10, 0.20]; CF = [0.01, 0.03, 0.05, 0.10, 0.20]; PF = [0.01, 0.05, 0.10]
    ax = axs[0, 0]
    for k, c in enumerate(ORDER):
        for p, ls, mf in (("strip_edge", "-", LC6[c]), ("gap_centre", "--", "white")):
            v = np.array([T["timing"][f"{c}|{p}|{f}"]["paraplate_dt"] for f in TF])
            ax.errorbar(np.array(TF) * 100 * (1 + 0.025 * (k - 2.5)), v[:, 0], yerr=v[:, 1], color=LC6[c], ls=ls, lw=0.9, marker=LM6[c], ms=4, mfc=mf, mec=LC6[c], **EBK)
    ax.set_ylabel(r"$t_\mathrm{ParaPlate}-t_\mathrm{Elmer}$ (ns)"); ax.set_title("(a) ParaPlate time shift (NINO, leading edge)", fontsize=8.6)
    ax.text(0.03, 0.04, "solid: strip edge   dashed: gap centre", transform=ax.transAxes, fontsize=7, va="bottom", color=INK2)
    ax.set_ylim(0, 3.5)
    ax = axs[0, 1]
    for p, pl, col in (("centre", "centre", NAVY), ("strip_edge", "strip edge", "#257DE0"), ("gap_centre", "gap centre", "#C98A00")):
        v = np.array([[T["timing"][f"{c}|{p}|{f}"]["elmer_sigwc"] for f in TF] for c in ORDER])   # (6,3,2)
        med = np.median(v[:, :, 0], 0); lo = v[:, :, 0].min(0); hi = v[:, :, 0].max(0); e = np.median(v[:, :, 1], 0)
        ax.fill_between(np.array(TF) * 100, lo, hi, color=col, alpha=0.15, lw=0)
        ax.errorbar(np.array(TF) * 100, med, yerr=e, color=col, lw=1.1, marker="o", ms=4, label=pl, **EBK)
    ax.set_ylabel(r"$\sigma_t$ (ns), Elmer"); ax.set_title("(b) time resolution, NINO, ToT-corrected", fontsize=8.6)
    ax.set_ylim(0.4, 1.6); ax.legend(loc="lower left", fontsize=7.2, frameon=False, ncol=3)
    ax.text(0.97, 0.95, "line: median of 6 layouts\nband: layout range", transform=ax.transAxes, fontsize=7, ha="right", va="top", color=INK2)
    for a in axs.flat:
        a.xaxis.set_minor_formatter(NullFormatter())
    for a in axs[0]:
        a.set_xscale("log"); a.xaxis.set_minor_formatter(NullFormatter()); a.set_xticks([5, 10, 20]); a.set_xticklabels(["5", "10", "20"]); a.set_xlim(4, 25)
        a.set_xlabel("NINO threshold (% of centre amplitude)", fontsize=8.2); a.grid(color=GRID, lw=0.5)
    ax = axs[1, 0]
    for k, c in enumerate(ORDER):
        v = np.array([T["cluster"][f"{c}|strip_edge|{f}"]["paraplate_diff"] for f in CF])
        ax.errorbar(np.array(CF) * 100 * (1 + 0.03 * (k - 2.5)), v[:, 0], yerr=v[:, 1], color=LC6[c], lw=0.9, marker=LM6[c], ms=4, label=f"{c} ($g$ = {LAY[c][2]:g})", **EBK)
    ax.axhline(0, color=INK2, lw=0.6); ax.set_ylim(-0.75, 0.05)
    ax.set_ylabel("ParaPlate $-$ Elmer"); ax.set_title("(c) two-strip fraction at the strip edge", fontsize=8.6)
    ax.set_xticks([1, 3, 5, 10, 20]); ax.set_xticklabels(["1", "3", "5", "10", "20"])
    ax = axs[1, 1]
    for k, c in enumerate(ORDER):
        v = np.array([T["position"][f"{c}|{f}"]["paraplate_ratio"] for f in PF]); n_ = np.array([T["position"][f"{c}|{f}"]["nebem2_ratio"] for f in PF])
        xx = np.array(PF) * 100 * (1 + 0.03 * (k - 2.5))
        ax.errorbar(xx, v[:, 0], yerr=v[:, 1], color=LC6[c], lw=0.9, marker=LM6[c], ms=4, **EBK)
        ax.errorbar(xx, n_[:, 0], yerr=n_[:, 1], color=LC6[c], lw=0.7, ls=":", marker=LM6[c], ms=3, mfc="white", **EBK)
    ax.axhline(1, color=CE, lw=0.8)
    ax.set_ylabel("residual / Elmer residual"); ax.set_title("(d) position resolution: ParaPlate (solid), neBEM (dotted)", fontsize=8.6)
    ax.set_xticks([1, 5, 10]); ax.set_xticklabels(["1", "5", "10"]); ax.set_ylim(0.85, 2.2)
    for a in axs[1]:
        a.set_xscale("log"); a.xaxis.set_minor_formatter(NullFormatter()); a.set_xlabel("strip threshold (% of centre charge)", fontsize=8.2); a.grid(color=GRID, lw=0.5)
    axs[1, 0].set_xticks([1, 3, 5, 10, 20]); axs[1, 0].set_xticklabels(["1", "3", "5", "10", "20"]); axs[1, 0].set_xlim(0.8, 25)
    axs[1, 1].set_xticks([1, 5, 10]); axs[1, 1].set_xticklabels(["1", "5", "10"]); axs[1, 1].set_xlim(0.8, 12)
    h, l = axs[1, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, -0.005), fontsize=7.6, frameon=False, ncol=6, columnspacing=0.8, handletextpad=0.3)
    fig.subplots_adjust(hspace=0.42, wspace=0.25, bottom=0.14, top=0.95); save(fig, "t_thr")
