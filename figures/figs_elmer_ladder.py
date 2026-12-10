"""Elmer 3D convergence and cost (timed ladder), and accuracy vs cost of Elmer and neBEM."""
import os as _os
# repository root (folder with CITATION.cff) and data folder ($RPC_DATA, default <repo>/data)
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_REPO = _HERE
while not _os.path.isfile(_os.path.join(_REPO, "CITATION.cff")) and _os.path.dirname(_REPO) != _REPO:
    _REPO = _os.path.dirname(_REPO)
DATA = _os.environ.get("RPC_DATA", _os.path.join(_REPO, "data"))
_os.chdir(_HERE)
_os.makedirs(_REPO + "/figures/out", exist_ok=True)
import sys, csv, json, numpy as np
sys.path.insert(0, _REPO + "/analysis/common")
from pubstyle import *
import pubstyle as _ps; _ps.OUT=_REPO + '/figures/out/'
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
from matplotlib.lines import Line2D
D = DATA + "/study/cases/"
EL = json.load(open(_REPO + "/analysis/convergence/elmer_ladder.json"))
lad = [x for x in csv.DictReader(open(D + "elmer_ladder_timed/ladder.csv")) if x["status"] == "ok"]
nb = [x for x in csv.DictReader(open(DATA + "/study/cases/nebem_v2/ladder_metrics.csv")) if x["variant"] == "aligned_nohc_cell"]
sol = [x for x in csv.DictReader(open(D + "nebem_v2/solves.csv")) if x["variant"] == "aligned_nohc_cell"]
LAY = {"V01": (2.8, 0.2), "V04": (1.6, 0.2), "V08": (0.8, 0.2), "V06": (1.0, 0.3), "V02": (2.6, 0.5), "V07": (0.7, 0.65)}
LAYF = ["V01", "V04", "V07"]   # accuracy-vs-cost panel: three layouts keep it readable
COL = {"V01": "#0072B2", "V04": "#009E73", "V07": "#CC79A7"}
S = ["1.4", "1.0", "0.7", "0.5"]
fig, axs = plt.subplots(3, 3, figsize=(DC, 6.6))
for ax, c, pl in zip(axs[:2].flat, LAY, "abcdef"):
    rows = {x["s"]: x for x in lad if x["id"] == c}
    N = np.array([float(rows[s]["nodes"]) for s in S]) / 1e6
    e = EL[c]
    for key, col, mk, ls, lab in (("s", BLUE, "s", "-", r"on the glass surfaces ($\Delta V_w$)"), ("m", BLACK, "o", "--", r"at mid-gap ($V_w$)")):
        y = [e["vs_finest"][s][key] for s in S[:-1]]
        ax.plot(N[:-1], y, color=col, marker=mk, ms=3.4, lw=1.0, ls=ls, label=lab + ": difference to finest mesh")
        est = e["richardson"][key]
        ax.plot([N[-1]], [est["err_s0.5"]], ls="none", marker=mk, ms=4.5, mfc="none", mec=col, mew=0.9)
        ax.plot([N[-2]], [est["err_s0.7"]], ls="none", marker=mk, ms=4.5, mfc="none", mec=col, mew=0.9)
        ax.text(N[0] * 0.93, y[0] * (1.35 if key == "s" else 0.55), f"$p$={est['order']:.1f}", color=col, fontsize=6.5, ha="center")
    ax.axhline(e["nebem_production"]["s"], color=ORANGE, lw=0.9, ls=":")
    ax.text(21, e["nebem_production"]["s"] * 0.80, "neBEM production (surface)", color=ORANGE, fontsize=6.2, ha="right", va="top")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(0.005, 1.0); ax.set_xlim(0.6, 22)
    ax.xaxis.set_major_locator(FixedLocator([1, 2, 5, 10, 20])); ax.xaxis.set_major_formatter(FixedFormatter(["1", "2", "5", "10", "20"])); ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("nodes ($10^6$)"); w, g = LAY[c]
    ax.text(0.97, 0.04, f"{c}: $w$={w:g}, $g$={g:g} cm", transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5)
    label(ax, f"({pl})")
for ax in axs[:2, 0]: ax.set_ylabel("rms difference (%)")
for ax in axs[:2].flat: logticks(ax, "y", ticks=(0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1))
for ax in axs[0]: ax.set_xlabel("")
# (d) time per phase
N = np.array([float(x["nodes"]) for x in lad]) / 1e6
ax = axs[2, 0]
for k, col, lab in (("gmsh_s", GREEN, "gmsh"), ("solve_s", BLUE, "ElmerSolver (one strip)"), ("export_s", ORANGE, "Garfield export"), ("grid_s", GREY, "ElmerGrid")):
    y = np.array([float(x[k]) for x in lad]) / 60; p = np.polyfit(np.log(N), np.log(y), 1)
    ax.plot(N, y, ls="none", marker="o", ms=3, color=col, label=f"{lab} $\\propto N^{{{p[0]:.2f}}}$")
    xx = np.geomspace(0.7, 18, 20); ax.plot(xx, np.exp(np.polyval(p, np.log(xx))), color=col, lw=0.7)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("nodes ($10^6$)"); ax.set_ylabel("wall time (min)"); ax.set_ylim(0.03, 300)
ax.legend(fontsize=5.8, loc="upper left", handletextpad=0.2); label(ax, "(g)")
# (e) memory per phase
ax = axs[2, 1]
for k, col, lab in (("solve_GB", BLUE, "ElmerSolver"), ("export_GB", ORANGE, "Garfield export"), ("gmsh_GB", GREEN, "gmsh"), ("grid_GB", GREY, "ElmerGrid")):
    y = np.array([float(x[k]) for x in lad]); b = float(np.median(y / N))
    ax.plot(N, y, ls="none", marker="o", ms=3, color=col, label=f"{lab}: {b:.2f} GB per $10^6$ nodes")
    xx = np.geomspace(0.7, 25, 20); ax.plot(xx, b * xx, color=col, lw=0.7)
ax.axhline(31, color=VERM, lw=0.7, ls="--"); ax.text(24, 36, "31 GB (this machine)", color=VERM, fontsize=6.2, ha="right", va="bottom")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(0.2, 2000); ax.set_xlabel("nodes ($10^6$)"); ax.set_ylabel("peak memory (GB)")
ax.legend(fontsize=5.8, loc="upper left", handletextpad=0.2); label(ax, "(h)")
for a in axs[2, :2]:
    a.xaxis.set_major_locator(FixedLocator([1, 2, 5, 10])); a.xaxis.set_major_formatter(FixedFormatter(["1", "2", "5", "10"])); a.xaxis.set_minor_formatter(NullFormatter())
# (f) accuracy vs cost, one strip
ax = axs[2, 2]
for c in LAYF:
    rows = {x["s"]: x for x in lad if x["id"] == c}
    t = [(float(rows[s]["gmsh_s"]) + float(rows[s]["grid_s"]) + float(rows[s]["solve_s"]) + float(rows[s]["export_s"])) / 60 for s in S]
    y = [EL[c]["vs_finest"][s]["s"] for s in S[:-1]] + [EL[c]["richardson"]["s"]["err_s0.5"]]
    ax.plot(t, y, color=COL[c], marker="o", ms=3, lw=1.0)
    nr = sorted(((int(x["elements"]), float(x["L2_s"])) for x in nb if x["id"] == c))
    tt = {int(x["elements"]): float(x["wall_s"]) / 60 for x in sol if x["id"] == c}
    ax.plot([tt[n] for n, _ in nr if n in tt], [v for n, v in nr if n in tt], color=COL[c], marker="s", ms=3, lw=1.0, ls="--", label=c)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("wall time for one strip (min)"); ax.set_ylabel("surface error (%)")
ax.set_ylim(0.004, 5); logticks(ax, "y", ticks=(0.01, 0.1, 1)); label(ax, "(i)")
h = [Line2D([], [], color=COL[c], lw=1.2) for c in LAYF] + [Line2D([], [], color=GREY, marker="o", ms=3), Line2D([], [], color=GREY, marker="s", ms=3, ls="--")]
ax.legend(h, LAYF + ["Elmer (full lines)", "neBEM (dashed)"], fontsize=5.8, loc="lower left", ncol=1, handlelength=1.6)
h, l = axs[0, 0].get_legend_handles_labels()
h += [Line2D([], [], ls="none", marker="o", mfc="none", mec=GREY, ms=4.5)]; l += ["Richardson estimate of the error (two finest levels)"]
fig.legend(h, l, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.01), fontsize=6.5)
fig.subplots_adjust(hspace=0.42, wspace=0.3, top=0.94)
save(fig, "h3_elmer_convergence_cost")
