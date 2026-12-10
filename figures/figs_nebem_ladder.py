"""neBEM convergence on uniform meshes: one panel per layout, error vs element size h."""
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
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter, NullLocator
rows = [x for x in csv.DictReader(open(DATA + "/study/cases/nebem_v2/ladder_metrics.csv")) if x["variant"] == "aligned_nohc_cell"]
sol = {(x["id"], round(float(x["e"]), 6)): x for x in csv.DictReader(open(
    DATA + "/study/cases/nebem_v2/solves.csv")) if x["variant"] == "aligned_nohc_cell"}
LAY = {"V01": (2.8, 0.2), "V04": (1.6, 0.2), "V08": (0.8, 0.2), "V06": (1.0, 0.3), "V02": (2.6, 0.5), "V07": (0.7, 0.65)}
PROD = {"V01": 0.28, "V02": 0.216667, "V04": 0.266667, "V06": 0.333333, "V07": 0.233334, "V08": 0.200000}
fig, axs = plt.subplots(2, 3, figsize=(DC, 4.3), sharex=True, sharey=True)
fits = {}
for ax, c, pl in zip(axs.flat, LAY, "abcdef"):
    best = {int(x["elements"]): x for x in rows if x["id"] == c}
    r = sorted(best.items())
    h = np.array([float(k) for k, _ in r]); S = np.array([float(x["L2_s"]) for _, x in r]); M = np.array([float(x["L2_m"]) for _, x in r])
    ax.axhline(1.0, color=GREY, lw=0.5, ls=":")
    ax.plot(h, S, color=BLUE, marker="s", ms=3.4, lw=1.1, label=r"on the glass surfaces ($\Delta V_w$)")
    ax.plot(h, M, color=BLACK, marker="o", ms=3.0, lw=1.0, ls="--", label=r"at mid-gap ($V_w$, $y$=0)")
    fits[c] = {}
    for y, col, lab, yo in ((S, BLUE, "s", 0.80), (M, BLACK, "m", 0.68)):
        p = np.polyfit(np.log(h), np.log(y), 1)[0]; fits[c][lab] = round(float(-p), 2)
    hp = PROD[c]
    sp = min(((k, v) for k, v in sol.items() if k[0] == c), key=lambda t: abs(t[0][1] - hp))[1]
    xp = best[int(sp["elements"])]
    ax.plot([int(sp["elements"])], [float(xp["L2_s"])], marker="o", ms=8, mfc="none", mec=ORANGE, mew=1.2, zorder=5)
    for (n_, x_), s_ in zip(r, S):
        ax.annotate(f"{x_['m']}", (n_, s_), xytext=(0, 4.5), textcoords="offset points", ha="center", fontsize=6, color=BLUE)
    n_in = int(xp["m"]); ng = int(xp["n_gap"])
    ax.text(0.03, 0.04, f"production: $h$={hp:.3f} cm, {int(sp['elements'])/1e3:.0f}k el.,\n"
                        f"{float(sp['wall_s'])/60:.0f} min, {float(sp['maxrss_kB'])/1048576:.0f} GB per strip",
            transform=ax.transAxes, fontsize=6.2, va="bottom", color=ORANGE)
    w, g = LAY[c]
    ax.text(0.97, 0.95, f"{c}: $w$={w:g}, $g$={g:g} cm", transform=ax.transAxes, ha="right", va="top", fontsize=7.5)
    ax.text(0.03, 0.235, f"error $\\propto N^{{-{fits[c]['s']:.1f}}}$ (surface), $N^{{-{fits[c]['m']:.1f}}}$ (mid-gap)", transform=ax.transAxes, va="bottom", fontsize=6.3, color=GREY) if False else ax.text(0.03, 0.175, f"error $\\propto N^{{-{fits[c]['s']:.1f}}}$ (surface), $N^{{-{fits[c]['m']:.1f}}}$ (mid-gap)", transform=ax.transAxes, va="bottom", fontsize=6.3, color=GREY)
    if c == "V02": ax.annotate("0.5 cm gap meshed with 2 elements", (1.25e4, 2.3), fontsize=6, color=GREY, ha="center")
    if c == "V06": ax.annotate("0.05 cm sliver at the strip edge", (1.15e4, 0.12), fontsize=6, color=GREY, ha="center")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(3.2e3, 3.3e4); ax.set_ylim(0.008, 5)
    label(ax, f"({pl})")
for ax in axs[1]:
    ax.set_xlabel("number of boundary elements $N$")
    ax.xaxis.set_major_locator(FixedLocator([5e3, 1e4, 2e4, 3e4])); ax.xaxis.set_major_formatter(FixedFormatter(["5000", "10 000", "20 000", "30 000"]))
    ax.xaxis.set_minor_formatter(NullFormatter())
for ax in axs[:, 0]:
    ax.set_ylabel("rms difference to Elmer (%)"); logticks(ax, "y", ticks=(0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2))
h, l = axs[0, 0].get_legend_handles_labels()
from matplotlib.lines import Line2D
h.append(Line2D([], [], ls="none", marker="o", ms=8, mfc="none", mec=ORANGE, mew=1.2)); l.append("production mesh; numbers: elements across the strip")
fig.legend(h, l, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.045))
fig.subplots_adjust(hspace=0.12, wspace=0.08)
save(fig, "h1_nebem_convergence")
json.dump(fits, open(_REPO + "/figures/out/info_h1.json", "w"), indent=1); print(fits)
