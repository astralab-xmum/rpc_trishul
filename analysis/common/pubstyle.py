"""Publication style (Nucl. Instrum. Methods A): Times-like serif, 8 pt, inward ticks on all sides,
colour-blind-safe Okabe-Ito colours, vector PDF output. SC = single column (90 mm), DC = double (190 mm)."""
import os as _os
# repository root (folder with CITATION.cff) and data folder ($RPC_DATA, default <repo>/data)
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_REPO = _HERE
while not _os.path.isfile(_os.path.join(_REPO, "CITATION.cff")) and _os.path.dirname(_REPO) != _REPO:
    _REPO = _os.path.dirname(_REPO)
DATA = _os.environ.get("RPC_DATA", _os.path.join(_REPO, "data"))
import os, glob
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
import numpy as np

for f in glob.glob("/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyretermes-*.otf"):
    fm.fontManager.addfont(f)

MM = 1 / 25.4
SC, DC, MC = 90 * MM, 190 * MM, 140 * MM

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["TeX Gyre Termes"], "mathtext.fontset": "stix",
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 7, "legend.frameon": False, "legend.handlelength": 1.8, "legend.borderaxespad": 0.4,
    "axes.linewidth": 0.6, "lines.linewidth": 1.0, "lines.markersize": 3.5, "patch.linewidth": 0.5,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "xtick.major.size": 3.0, "ytick.major.size": 3.0, "xtick.minor.size": 1.6, "ytick.minor.size": 1.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.minor.width": 0.45, "ytick.minor.width": 0.45,
    "xtick.minor.visible": True, "ytick.minor.visible": True,
    "axes.grid": False, "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    "pdf.fonttype": 42, "figure.dpi": 150, "axes.unicode_minus": True,
})

# Okabe-Ito
BLACK, ORANGE, SKY, GREEN, YELLOW, BLUE, VERM, PURPLE = "#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7"
GREY = "#7F7F7F"
SOLVER = {"Elmer": dict(color=BLACK, marker="o", ls="-"), "neBEM": dict(color=BLUE, marker="s", ls="--"),
          "ParaPlate": dict(color=VERM, marker="^", ls=":")}
CLS = {"stable": GREEN, "degraded": ORANGE, "broken": VERM}

OUT = _REPO + "/figures/out/"
os.makedirs(OUT, exist_ok=True)


def case_colors(cases_by_width):
    cm = plt.get_cmap("viridis")
    n = len(cases_by_width)
    return {c: cm(0.05 + 0.80 * i / (n - 1)) for i, c in enumerate(cases_by_width)}


def label(ax, s, x=None, y=None, **kw):
    """panel label just above the top-left corner of the axes (journal style)"""
    kw.pop("color", None)
    ax.text(-0.02 if x is None else x, 1.02 if y is None else y, s, transform=ax.transAxes, ha="right" if x is None else "left",
            va="bottom", fontsize=8, fontweight="bold")


def logticks(ax, axis="y", ticks=(0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1), pow10=False):
    from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
    a = ax.yaxis if axis == "y" else ax.xaxis
    labs = [f"$10^{{{int(round(np.log10(t)))}}}$" for t in ticks] if pow10 else [f"{t:g}" for t in ticks]
    a.set_major_locator(FixedLocator(ticks)); a.set_major_formatter(FixedFormatter(labs))
    a.set_minor_formatter(NullFormatter())


def save(fig, name):
    fig.savefig(OUT + name + ".pdf")
    fig.savefig(OUT + name + ".png", dpi=250)
    plt.close(fig)
