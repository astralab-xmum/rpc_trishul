#!/usr/bin/env python3
"""Common analysis of the strip-layout / detector-edge study, identical for neBEM and Elmer.

    python3 analyze_cases.py --cases <dir> --prefix neBEM|Elmer|ParaPlate --out <results dir> [--drift map]
                            [--threshold 0.10] [--alpha 50 100] [--anode auto|top|bottom]

<dir> holds one folder per case, named case_<ID> (or <ID>), each with
    <prefix>_weighting_top_strip<k>_XYZ.dat     (k = 1..N; missing k are mirrored from N+1-k)
    variant.json   or   RPCGeom.hh               (N, strip width and gap are read from either)
For every complete case
it builds the response of the whole top strip plane to a track at every position
(t, s) of the 1 mm grid, and from that the bulk and edge variables written to
summary.csv.

Track model: a straight track perpendicular to the plates at (t, s). A charge q that
crosses the full gas gap induces  dW_j(t, s) = Vw_j(t, +0.1, s) - Vw_j(t, -0.1, s)
(in units of q) on strip j (Ramo). The plane signal is Q = sum_j dW_j; the share of
strip j is dW_j / Q; the reconstructed position is the hit strip (largest share) or
the charge centroid sum_j c_j dW_j / Q. The cluster size is the number of strips with
share >= threshold (default 10 %).

dW is the charge induced by ONE charge crossing the full gap (equivalently: the total
electron + ion charge of an avalanche, which is the same for any start point because
Vw(top) - Vw(bottom) is what the electron and the ions together see). The prompt
electron signal of an exponential avalanche is instead weighted towards the anode:
--alpha gives the "A[alpha]" variables, which repeat the sharing / edge variables with
the avalanche-weighted dWa (see avalanche_weights). step3 is the full answer.

Strips not solved (STRIPS=half) are taken as mirror images: strip k <-> N+1-k, t -> -t.

Outputs (results/):
    summary.csv, summary.md                    one row per variant
    track_scan/<ID>_across.csv                 track moved across the strips (s = +-2.2 averaged)
    track_scan/<ID>_along_centre.csv           track moved along the centre strip (t = 0)
    track_scan/<ID>_along_outer.csv            track moved along the outermost strip
    maps/<ID>.npz                              2-D maps: Q/Qbulk, hit strip, cluster size, centroid bias
    plots/p1..p6_*.png
"""
import argparse, copy, csv, glob, json, os, sys, warnings
import numpy as np

warnings.filterwarnings("ignore", category=RuntimeWarning)   # empty slices outside the gas

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stripio import Map

S0 = 2.2              # cm along the strip for the "across" scan (clear of spacer and ends)
T_EDGE_GAS = 4.5      # gas edge (side spacer)
EDGE_STRIP = 4.4      # outer strip edge for every variant (active region 8.8 cm)
# variables repeated with the avalanche-weighted signal (--alpha)
AVAL_KEYS = ("B6", "B7", "B8 centroid", "E2", "E3 edge_t90", "E5 max |centroid bias| in outer cell [cm]",
             "E6 mean cluster size, inner", "E6 mean cluster size, outer", "S1 Q/Qbulk at s=4.4, outer", "C1")


def interp_cross(u, f, thr):
    """Last u at which f >= thr when moving outwards (u increasing); linear interpolation."""
    ok = np.isfinite(f)
    u, f = u[ok], f[ok]
    idx = np.where(f >= thr)[0]
    if len(idx) == 0:
        return float("nan")
    i = idx[-1]
    if i == len(u) - 1:
        return float(u[i])
    return float(u[i] + (u[i + 1] - u[i]) * (f[i] - thr) / (f[i] - f[i + 1]))


def at(u, f, x):
    ok = np.isfinite(f)
    return float(np.interp(x, u[ok], f[ok])) if ok.any() else float("nan")


def case_meta(d):
    """N, width, gap of a case folder, from variant.json or the case's RPCGeom.hh."""
    import re
    jf = os.path.join(d, "variant.json")
    if os.path.exists(jf):
        m = json.load(open(jf))
    else:
        t = open(os.path.join(d, "RPCGeom.hh")).read()
        get = lambda name, ty="double": float(re.search(rf"constexpr\s+{ty}\s+{name}\s*=\s*([^;]+);", t).group(1))
        n, w, g = int(get("nStrips", "int")), get("stripWidth"), get("stripGap")
        m = {"n_strips": n, "width_cm": w, "gap_cm": g, "pitch_cm": w + g,
             "strip_centres_cm": [(i - (n - 1) / 2) * (w + g) for i in range(n)]}
    m["id"] = os.path.basename(os.path.normpath(d)).replace("case_", "")
    mf = os.path.join(d, "mesh_settings.txt")
    if os.path.exists(mf):
        m["mesh"] = open(mf).read().strip()
    return m


class Variant:
    def __init__(self, run_dir, prefix, alphas=(), anode="top"):
        self.dir = run_dir
        m = case_meta(run_dir)
        self.meta = m
        self.id, self.n, self.w, self.g, self.p = m["id"], m["n_strips"], m["width_cm"], m["gap_cm"], m["pitch_cm"]
        self.c = (self.n + 1) // 2
        self.centres = np.array(m["strip_centres_cm"])
        fn = lambda k: os.path.join(run_dir, f"{prefix}_weighting_top_strip{k}_XYZ.dat")
        have = {k for k in range(1, self.n + 1) if os.path.exists(fn(k))}
        if self.c not in have:
            raise FileNotFoundError("centre-strip map missing")
        missing = [k for k in range(1, self.n + 1) if k not in have and (self.n + 1 - k) not in have]
        if missing:
            raise FileNotFoundError(f"maps missing for strips {missing} and their mirror images")
        self.mirrored = sorted(k for k in range(1, self.n + 1) if k not in have)
        M = Map(fn(self.c))
        self.t, self.y, self.s = M.x, M.y, M.z
        if not np.allclose(self.t, -self.t[::-1]):
            raise ValueError("x grid is not symmetric; mirroring impossible")
        self.act = M.act
        self.Vc, self.Ec = M.V, M.Fy
        self.dW = np.zeros((self.n, len(self.t), len(self.s)))
        # avalanche-weighted proxy (see avalanche_weights): one array per alpha
        self.dWa = {al: np.zeros_like(self.dW) for al in alphas}
        wts = {al: avalanche_weights(self.y, al, anode) for al in alphas}
        self.full = {}
        for k in sorted(have):
            Mk = M if k == self.c else Map(fn(k))
            self.dW[k - 1] = Mk.V[:, -1, :] - Mk.V[:, 0, :]
            dV = np.diff(Mk.V, axis=1)                       # [ix, iy-interval, iz]
            for al, wy in wts.items():
                self.dWa[al][k - 1] = np.einsum("y,xyz->xz", wy, dV)
            if k != self.c:
                self.full[k] = Mk.V
        for k in self.mirrored:
            self.dW[k - 1] = self.dW[self.n - k][::-1, :]
            for al in self.dWa:
                self.dWa[al][k - 1] = self.dWa[al][self.n - k][::-1, :]
        self.rpc_elem = m.get("rpc_elem_cm", float("nan"))
        self.sym_warning = os.path.exists(os.path.join(run_dir, ".sym_warning"))
        self.mesh = m.get("mesh", "")


def avalanche_weights(y, alpha, anode):
    """Weights per y-interval for the avalanche-weighted plane signal.

    An avalanche that starts at the cathode grows like exp(alpha * distance) towards the anode, so the
    prompt (electron) charge induced on strip j is ~ sum_i n(y_i) * dVw_j,i with n the number of
    electrons crossing interval i. Normalised to sum(w) = number of intervals, so that alpha = 0 gives
    exactly dW = Vw(top) - Vw(bottom). For large alpha the result approaches the weighting field next
    to the anode glass, times the gap. Intervals are 0.01 cm on the common grid, so alpha*0.01 should
    stay below ~1 (alpha <= 100/cm) for this to be meaningful."""
    ym = 0.5 * (y[1:] + y[:-1])
    d = (ym - y.max()) if anode == "top" else (y.min() - ym)     # <= 0, 0 at the anode
    w = np.exp(alpha * d)
    return w * len(w) / w.sum()


def analyse(V, drift, thr):
    t, s, n, p, cen = V.t, V.s, V.n, V.p, V.centres
    iy0 = int(np.abs(V.y).argmin())
    act2 = V.act[:, iy0, :]
    T, S = np.meshgrid(t, s, indexing="ij")
    dW = np.where(act2[None], V.dW, np.nan)
    Q = dW.sum(axis=0)
    bulk = act2 & (np.maximum(np.abs(T), np.abs(S)) > 1.5) & (np.maximum(np.abs(T), np.abs(S)) < 3.5)
    Qb = float(np.nanmean(Q[bulk]))
    share = dW / Q
    hit = np.argmax(np.nan_to_num(share, nan=-1), axis=0) + 1
    csize = np.sum(share >= thr, axis=0)
    centroid = np.einsum("j,jab->ab", cen, dW) / Q
    bias = centroid - T
    for a in (hit, csize):
        a[~act2] = 0
    out2d = {"t": t, "s": s, "Q_rel": Q / Qb, "hit_strip": hit, "cluster_size": csize, "centroid_bias": bias}
    ey_rel = None
    if drift is not None:
        Md, Eb = drift
        ey_rel = np.where(act2, Md.Fy[:, iy0, :] / Eb, np.nan)
        out2d["Ey_over_Ebulk"] = ey_rel

    # ---------- scans
    sel = [int(np.abs(s - S0).argmin()), int(np.abs(s + S0).argmin())]
    avg_s = lambda a: np.nanmean(np.stack([a[..., i] for i in sel]), axis=0)
    across = {"t": t, "Q": avg_s(Q), "Q_rel": avg_s(Q) / Qb,
              "centroid": avg_s(centroid), "dW": np.stack([avg_s(dW[j]) for j in range(n)])}
    across["share"] = across["dW"] / across["Q"]
    across["hit_strip"] = np.argmax(np.nan_to_num(across["share"], nan=-1), axis=0) + 1
    across["cluster_size"] = np.sum(across["share"] >= thr, axis=0)
    across["bias"] = across["centroid"] - t
    across["digital_error"] = cen[across["hit_strip"] - 1] - t
    if ey_rel is not None:
        across["Ey_rel"] = avg_s(ey_rel)
    okA = np.isfinite(across["Q"])
    for k in ("hit_strip", "cluster_size"):
        across[k] = np.where(okA, across[k], 0)

    def along(tc):
        i = int(np.abs(t - tc).argmin())
        d = {"s": s, "t_cm": float(t[i]), "Q": Q[i], "Q_rel": Q[i] / Qb, "dW": dW[:, i, :]}
        d["share"] = d["dW"] / d["Q"]
        d["cluster_size"] = np.where(np.isfinite(d["Q"]), np.sum(d["share"] >= thr, axis=0), 0)
        if ey_rel is not None:
            d["Ey_rel"] = ey_rel[i]
        return d
    al_c, al_o = along(0.0), along(cen[-1])

    # ---------- variables
    f = {"id": V.id, "n_strips": n, "width_cm": V.w, "gap_cm": V.g, "pitch_cm": p, "width/pitch": V.w / p,
         "RPC_ELEM_cm": V.rpc_elem, "mesh": V.mesh, "symmetry_warning": int(V.sym_warning),
         "mirrored_strips": " ".join(map(str, V.mirrored))}
    pos = t >= 0
    tp = t[pos]
    inner_lim = cen[-1] - p / 2                  # inner cells end here; the outer cell starts
    inner = okA & (np.abs(t) <= inner_lim + 1e-9)
    outer = okA & (t >= inner_lim - 1e-9)
    # bulk / centre strip
    ix0 = int(np.abs(t).argmin())
    vt = np.mean([V.Vc[:, iy0, i] for i in sel], axis=0)
    pk = vt[ix0]
    half = lambda side: interp_cross(tp, (vt[pos] if side > 0 else vt[::-1][pos]) / pk, 0.5)
    f["B1 plane signal Qbulk (dW sum, bulk mean)"] = Qb
    f["B2 centre strip dW at its centre"] = at(t, across["dW"][V.c - 1], 0.0)
    f["B3 centre strip Vw mid-gap at its centre"] = float(pk)
    f["B4 centre strip Ew,y mid-gap at its centre [1/cm]"] = float(np.mean([V.Ec[ix0, iy0, i] for i in sel]))
    f["B5 centre strip FWHM / pitch"] = (half(+1) + half(-1)) / p
    f["B6 neighbour share at centre-strip centre"] = at(t, across["share"][V.c - 2], 0.0) if n > 1 else 0.0
    # fine sampling of the inner region for sharing / position variables
    tf = np.linspace(-inner_lim, inner_lim, 4001) if inner_lim > 0 else np.array([0.0])
    dWf = np.array([np.interp(tf, t[okA], across["dW"][j][okA]) for j in range(n)])
    sf = dWf / dWf.sum(axis=0)
    second = np.sort(sf, axis=0)[-2] if n > 1 else np.zeros_like(tf)
    cf = (cen[:, None] * dWf).sum(axis=0) / dWf.sum(axis=0)
    f[f"B7 two-strip fraction, inner cells (2nd share >= {thr:.0%})"] = float(np.mean(second >= thr))
    f["B8 centroid rms error, inner cells [cm]"] = float(np.sqrt(np.mean((cf - tf) ** 2)))
    f["B8 binary rms p/sqrt(12) [cm]"] = p / np.sqrt(12)
    f["B9 plane signal min/max, inner cells"] = float(np.nanmin(across["Q"][inner]) / np.nanmax(across["Q"][inner]))
    # edges across the strips (t)
    f["E1 Q/Qbulk at outer strip centre"] = at(t, across["Q_rel"], cen[-1])
    f["E2 Q/Qbulk at outer strip edge (t=4.4)"] = at(t, across["Q_rel"], EDGE_STRIP)
    f["E3 edge_t90: last t with Q/Qbulk >= 0.9 [cm]"] = interp_cross(tp, across["Q_rel"][pos], 0.9)
    f["E3 edge_t50: last t with Q/Qbulk >= 0.5 [cm]"] = interp_cross(tp, across["Q_rel"][pos], 0.5)
    f["E4 outer strip dW peak / centre strip dW peak"] = at(t, across["dW"][-1], cen[-1]) / f["B2 centre strip dW at its centre"]
    ob = np.abs(across["bias"][outer & pos])
    f["E5 max |centroid bias| in outer cell [cm]"] = float(np.nanmax(ob)) if ob.size else float("nan")
    f["E5 max |centroid bias| in outer cell / pitch"] = f["E5 max |centroid bias| in outer cell [cm]"] / p
    f["E5 centroid bias at t=4.4 [cm]"] = at(t, across["bias"], EDGE_STRIP)
    f["E6 mean cluster size, inner cells"] = float(np.mean(across["cluster_size"][inner]))
    f["E6 mean cluster size, outer cell"] = float(np.mean(across["cluster_size"][outer & pos]))
    # edges along the strips (s) and the corner
    sp = s >= 0
    f["S1 Q/Qbulk at s=4.4, centre strip"] = at(s, al_c["Q_rel"], EDGE_STRIP)
    f["S1 Q/Qbulk at s=4.4, outer strip"] = at(s, al_o["Q_rel"], EDGE_STRIP)
    f["S2 edge_s90 along centre strip [cm]"] = interp_cross(s[sp], al_c["Q_rel"][sp], 0.9)
    f["S2 edge_s90 along outer strip [cm]"] = interp_cross(s[sp], al_o["Q_rel"][sp], 0.9)
    f["S3 Q/Qbulk next to central spacer (t=0, s=0.6)"] = at(s, al_c["Q_rel"], 0.6)
    ic = int(np.abs(t - EDGE_STRIP).argmin()); jc = int(np.abs(s - EDGE_STRIP).argmin())
    f["C1 Q/Qbulk at corner (4.4, 4.4)"] = float(Q[ic, jc] / Qb)
    if ey_rel is not None:
        f["D Ey/Ebulk at outer strip edge (t=4.4, s=2.2)"] = at(t, across["Ey_rel"], EDGE_STRIP)
        f["D edge_x95 of the drift field [cm]"] = interp_cross(tp, across["Ey_rel"][pos], 0.95)
    # quality
    g = V.Vc[V.act]
    f["Q1 Vw min in gas (centre strip)"], f["Q1 Vw max in gas (centre strip)"] = float(g.min()), float(g.max())
    for nm, flip in (("t", lambda a: a[::-1]), ("s", lambda a: a[:, :, ::-1])):
        both = V.act & flip(V.act)
        f[f"Q2 centre strip mirror_{nm} Vw rms"] = float(np.sqrt(np.mean((V.Vc - flip(V.Vc))[both] ** 2)))
    pairs = [(k, n + 1 - k) for k in range(1, V.c) if k in V.full and (n + 1 - k) in V.full]
    if pairs:
        f["Q3 worst strip k vs mirrored N+1-k Vw rms"] = max(
            float(np.sqrt(np.mean((V.full[a] - V.full[b][::-1])[V.act & V.act[::-1]] ** 2))) for a, b in pairs)
    return f, across, al_c, al_o, out2d


def write_scan(fn, coord, d, n):
    cols = [coord] + [k for k in ("Q", "Q_rel", "Ey_rel", "hit_strip", "cluster_size", "centroid", "bias", "digital_error") if k in d]
    with open(fn, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols + [f"dW_{j+1}" for j in range(n)] + [f"share_{j+1}" for j in range(n)])
        for i in range(len(d[coord])):
            if not np.isfinite(d["Q"][i]):
                continue
            row = [d[k][i] for k in cols] + list(d["dW"][:, i]) + list(d["share"][:, i])
            w.writerow([f"{v:.6g}" if isinstance(v, (float, np.floating)) else v for v in row])


# ------------------------------------------------------------------------------ plots
def make_plots(rows, res, outdir, drift_on):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(outdir, exist_ok=True)
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": "#E5E4E0", "legend.frameon": False, "savefig.dpi": 160})
    cols = plt.get_cmap("tab10")
    col = {r["id"]: cols(i % 10) for i, r in enumerate(rows)}
    lab = {r["id"]: f'{r["id"]}: N={r["n_strips"]}, w={r["width_cm"]:.3g}, g={r["gap_cm"]:.3g}' for r in rows}
    def edges(a):
        a.axvline(EDGE_STRIP, color="#8A8984", lw=0.9, ls="--"); a.axvline(T_EDGE_GAS, color="#1B2A41", lw=0.9, ls=":")

    # p1: plane signal vs track position across the strips
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.4), gridspec_kw={"width_ratios": [1.5, 1]})
    for r in rows:
        A = res[r["id"]][0]; m = A["t"] >= 0
        for a in ax:
            a.plot(A["t"][m], A["Q_rel"][m], color=col[r["id"]], lw=1.6, label=lab[r["id"]])
    if drift_on:
        A = res[rows[0]["id"]][0]; m = A["t"] >= 0
        for a in ax:
            a.plot(A["t"][m], A["Ey_rel"][m], color="black", lw=1.4, ls="-.", label="drift Ey/Ebulk (all variants)")
    for a in ax: edges(a)
    ax[0].set(xlabel="track position t [cm] (s = ±2.2)", ylabel="plane signal Q / Qbulk", title="Track moved across the strips")
    ax[1].set(xlim=(3.0, 4.55), xlabel="t [cm]", title="Zoom on the boundary  (-- strip edge 4.4, : gas edge 4.5)")
    ax[0].legend(fontsize=7.5, loc="lower left")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "p1_edge_across.png")); plt.close(fig)

    # p2: along the strips
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.2), sharey=True)
    for r in rows:
        _, Ac, Ao, _ = res[r["id"]]
        m = Ac["s"] >= 0
        ax[0].plot(Ac["s"][m], Ac["Q_rel"][m], color=col[r["id"]], lw=1.6, label=lab[r["id"]])
        ax[1].plot(Ao["s"][m], Ao["Q_rel"][m], color=col[r["id"]], lw=1.6)
    for a in ax: edges(a)
    ax[0].set(xlabel="track position s [cm] along the centre strip (t = 0)", ylabel="Q / Qbulk", title="Along the centre strip (spacer at s < 0.55)")
    ax[1].set(xlabel="s [cm] along the outermost strip", title="Along the outermost strip (strip end and corner)")
    ax[0].legend(fontsize=7.5, loc="lower left")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "p2_edge_along.png")); plt.close(fig)

    # p3: sharing curves per variant (full width)
    nrow = int(np.ceil(len(rows) / 2))
    fig, axs = plt.subplots(nrow, 2, figsize=(13, 2.5 * nrow), sharex=True, squeeze=False)
    for a, r in zip(axs.flat, rows):
        A = res[r["id"]][0]
        cm = plt.get_cmap("viridis")
        for j in range(r["n_strips"]):
            a.plot(A["t"], A["share"][j], color=cm(j / max(1, r["n_strips"] - 1)), lw=1.2)
        a.plot(A["t"], A["Q_rel"], color="black", lw=1.2, ls="--")
        edges(a); a.axvline(-EDGE_STRIP, color="#8A8984", lw=0.9, ls="--"); a.axvline(-T_EDGE_GAS, color="#1B2A41", lw=0.9, ls=":")
        a.set_ylim(-0.02, 1.08); a.set_title(lab[r["id"]], fontsize=9, loc="left")
    for a in axs.flat[len(rows):]: a.axis("off")
    for a in axs[-1]: a.set_xlabel("track position t [cm]")
    fig.suptitle("Share dW_j / Q of each strip (colours, strip 1 to N) and plane signal Q/Qbulk (dashed)", fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "p3_sharing.png")); plt.close(fig)

    # p4: position reconstruction and cluster size vs track position
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.2))
    for r in rows:
        A = res[r["id"]][0]; m = A["t"] >= 0
        ax[0].plot(A["t"][m], A["bias"][m], color=col[r["id"]], lw=1.4, label=lab[r["id"]])
        ax[1].step(A["t"][m], A["cluster_size"][m], where="mid", color=col[r["id"]], lw=1.2)
    for a in ax: edges(a)
    ax[0].axhline(0, color="#8A8984", lw=0.8)
    ax[0].set(xlabel="track position t [cm]", ylabel="centroid − true position [cm]", title="Centroid bias (pulls inwards at the edge)")
    ax[1].set(xlabel="track position t [cm]", ylabel="strips with share ≥ threshold", title="Cluster size")
    ax[0].legend(fontsize=7.5, loc="lower left")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "p4_position_cluster.png")); plt.close(fig)

    # p5: 2-D maps of Q/Qbulk (one quadrant)
    nc = 5; nr = int(np.ceil(len(rows) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(3.0 * nc, 3.0 * nr), squeeze=False)
    for a, r in zip(axs.flat, rows):
        M2 = res[r["id"]][3]; t, s = M2["t"], M2["s"]; mt, ms = t >= -0.05, s >= -0.05
        im = a.pcolormesh(t[mt], s[ms], M2["Q_rel"][np.ix_(mt, ms)].T, vmin=0.5, vmax=1.05, cmap="viridis", shading="auto")
        a.set_aspect("equal"); a.grid(False); a.set_title(lab[r["id"]], fontsize=8, loc="left")
        a.set_xlim(0, 4.5); a.set_ylim(0, 4.5)
    for a in axs.flat[len(rows):]: a.axis("off")
    fig.colorbar(im, ax=axs, fraction=0.02, label="Q / Qbulk")
    fig.suptitle("Plane signal vs track position, one quadrant (t across, s along the strips)", fontsize=10)
    fig.savefig(os.path.join(outdir, "p5_maps.png"), bbox_inches="tight"); plt.close(fig)

    # p6: variables vs pitch
    keys = [("E3 edge_t90: last t with Q/Qbulk >= 0.9 [cm]", "edge_t90 across strips [cm]"),
            ("E2 Q/Qbulk at outer strip edge (t=4.4)", "Q/Qbulk at outer strip edge"),
            ("E4 outer strip dW peak / centre strip dW peak", "outer / centre strip peak"),
            ("E5 max |centroid bias| in outer cell [cm]", "max |centroid bias|, outer cell [cm]"),
            ("B8 centroid rms error, inner cells [cm]", "centroid rms, inner cells [cm]"),
            ([k for k in rows[0] if k.startswith("B7")][0], "two-strip fraction, inner cells"),
            ("B6 neighbour share at centre-strip centre", "neighbour share (cross-talk)"),
            ("S1 Q/Qbulk at s=4.4, outer strip", "Q/Qbulk at strip end, outer strip")]
    fig, axs = plt.subplots(2, 4, figsize=(16, 7))
    for a, (k, ttl) in zip(axs.flat, keys):
        for r in rows:
            a.plot(r["pitch_cm"], r[k], "o", color=col[r["id"]], ms=7)
            a.annotate(r["id"], (r["pitch_cm"], r[k]), xytext=(3, 3), textcoords="offset points", fontsize=7)
        if k.startswith("B8"):
            ps = np.linspace(min(r["pitch_cm"] for r in rows), max(r["pitch_cm"] for r in rows), 50)
            a.plot(ps, ps / np.sqrt(12), "--", color="#8A8984", label="pitch/√12"); a.legend(fontsize=8)
        a.set_title(ttl, fontsize=10, loc="left"); a.set_xlabel("pitch [cm]")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "p6_trends_vs_pitch.png")); plt.close(fig)


# ------------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases", required=True, help="folder with case_<ID>/ subfolders")
    ap.add_argument("--prefix", required=True, help="map prefix: neBEM or Elmer")
    ap.add_argument("--out", required=True, help="results folder")
    ap.add_argument("--only", nargs="*", default=None, help="case IDs to include (default: all complete cases)")
    ap.add_argument("--drift", default=None, help="drift-field map on the same grid (optional)")
    ap.add_argument("--threshold", type=float, default=0.10, help="share threshold for cluster size")
    ap.add_argument("--alpha", type=float, nargs="*", default=[],
                    help="effective Townsend coefficients [1/cm] for the avalanche-weighted proxy (A variables)")
    ap.add_argument("--anode", choices=("top", "bottom", "auto"), default="auto",
                    help="side the electrons drift to (auto: higher potential of the drift map, else top)")
    a = ap.parse_args()
    drift = None
    if a.drift:
        Md = Map(a.drift)
        iy0 = int(np.abs(Md.y).argmin())
        X, Z = np.meshgrid(Md.x, Md.z, indexing="ij")
        b = Md.act[:, iy0, :] & (np.maximum(np.abs(X), np.abs(Z)) > 1.5) & (np.maximum(np.abs(X), np.abs(Z)) < 3.5)
        drift = (Md, float(np.mean(Md.Fy[:, iy0, :][b])))
        print(f"drift map: Ebulk = {drift[1]:.1f} V/cm")
    anode = a.anode
    if anode == "auto":
        anode = "top"
        if drift is not None:
            Md = drift[0]; ix, iz = int(np.abs(Md.x).argmin()), int(np.abs(Md.z).argmin())
            anode = "top" if Md.V[ix, -1, iz] > Md.V[ix, 0, iz] else "bottom"
    if a.alpha:
        print(f"avalanche proxy: alpha = {a.alpha} /cm, electrons drift to the {anode} plate")
    runs = sorted(d for d in glob.glob(os.path.join(a.cases, "*"))
                  if os.path.isdir(d) and not os.path.basename(d).startswith("_")
                  and (os.path.exists(os.path.join(d, "variant.json")) or os.path.exists(os.path.join(d, "RPCGeom.hh"))))
    if a.only:
        runs = [d for d in runs if os.path.basename(d).replace("case_", "") in a.only]
    rows, res = [], {}
    out = a.out
    for sub in ("track_scan", "maps", "plots"):
        os.makedirs(os.path.join(out, sub), exist_ok=True)
    for d in runs:
        try:
            V = Variant(d, a.prefix, a.alpha, anode)
            f, A, Ac, Ao, M2 = analyse(V, drift, a.threshold)
            for al in a.alpha:
                Va = copy.copy(V); Va.dW = V.dWa[al]
                fa = analyse(Va, None, a.threshold)[0]
                tag = f"A[alpha={al:g}/cm]"
                f[f"{tag} Qbulk_aval / Qbulk"] = fa["B1 plane signal Qbulk (dW sum, bulk mean)"] / f["B1 plane signal Qbulk (dW sum, bulk mean)"]
                for k in AVAL_KEYS:
                    kk = next((x for x in fa if x.startswith(k)), None)
                    if kk:
                        f[f"{tag} {kk}"] = fa[kk]
        except Exception as e:
            print(f"skip {os.path.basename(d)}: {e}"); continue
        rows.append(f); res[f["id"]] = (A, Ac, Ao, M2)
        write_scan(os.path.join(out, "track_scan", f"{V.id}_across.csv"), "t", A, V.n)
        write_scan(os.path.join(out, "track_scan", f"{V.id}_along_centre.csv"), "s", Ac, V.n)
        write_scan(os.path.join(out, "track_scan", f"{V.id}_along_outer.csv"), "s", Ao, V.n)
        np.savez_compressed(os.path.join(out, "maps", f"{V.id}.npz"), **M2)
        print(f"analysed {V.id}: N={V.n}" + (f", mirrored strips {V.mirrored}" if V.mirrored else ""))
    if not rows:
        sys.exit(f"No complete {a.prefix} cases in {a.cases} yet.")
    rows.sort(key=lambda r: r["id"])

    colsn = list(dict.fromkeys(k for r in rows for k in r))
    with open(os.path.join(out, "summary.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=colsn); wr.writeheader()
        for r in rows: wr.writerow(r)

    b7 = [k for k in rows[0] if k.startswith("B7")][0]
    show = [("n_strips", "N", 0), ("width_cm", "w", 3), ("gap_cm", "g", 3), ("pitch_cm", "p", 3), ("RPC_ELEM_cm", "RPC_ELEM", 3),
            ("B1 plane signal Qbulk (dW sum, bulk mean)", "Qbulk", 4), ("B6 neighbour share at centre-strip centre", "nbr share", 3),
            (b7, "2-strip frac", 3), ("B8 centroid rms error, inner cells [cm]", "centroid rms", 3),
            ("E3 edge_t90: last t with Q/Qbulk >= 0.9 [cm]", "edge_t90", 3), ("E2 Q/Qbulk at outer strip edge (t=4.4)", "Q edge", 3),
            ("E4 outer strip dW peak / centre strip dW peak", "outer/centre", 3), ("E5 max |centroid bias| in outer cell [cm]", "max bias", 3),
            ("S1 Q/Qbulk at s=4.4, outer strip", "Q strip end", 3), ("C1 Q/Qbulk at corner (4.4, 4.4)", "Q corner", 3)]
    lines = [f"# Strip-layout / detector-edge study ({a.prefix}): summary", "",
             "Active region N*w + (N-1)*g = 8.8 cm for every variant (outer strip edges at ±4.4 cm, gas edge ±4.5 cm).",
             f"Cluster-size threshold: share ≥ {a.threshold:.0%}. All variables: summary.csv. Definitions: README.md.", "",
             "| ID | " + " | ".join(x[1] for x in show) + " |", "|" + "---|" * (len(show) + 1)]
    for r in rows:
        lines.append(f"| {r['id']} | " + " | ".join(f"{r.get(k, float('nan')):.{d}f}" for k, _, d in show) + " |")
    lines += ["", "## Automatic observations", ""]
    def best(k, fn):
        rr = [r for r in rows if k in r and np.isfinite(r[k])]
        return fn(rr, key=lambda r: r[k]) if rr else None
    for k, fn, txt in (("E3 edge_t90: last t with Q/Qbulk >= 0.9 [cm]", max, "Uniform response closest to the boundary"),
                       ("E5 max |centroid bias| in outer cell [cm]", min, "Smallest centroid bias at the edge"),
                       ("E5 max |centroid bias| in outer cell / pitch", min, "Smallest edge bias relative to the pitch"),
                       ("B8 centroid rms error, inner cells [cm]", min, "Best centroid resolution in the bulk"),
                       ("B6 neighbour share at centre-strip centre", min, "Lowest cross-talk")):
        bb = best(k, fn)
        if bb: lines.append(f"- {txt}: {bb['id']} (N = {bb['n_strips']}, w = {bb['width_cm']:.3g}, g = {bb['gap_cm']:.3g} cm): {bb[k]:.4g}")
    bad = [r["id"] for r in rows if r["symmetry_warning"] or r["Q1 Vw min in gas (centre strip)"] < -0.02
           or r["Q1 Vw max in gas (centre strip)"] > 1.02
           or max(r["Q2 centre strip mirror_t Vw rms"], r["Q2 centre strip mirror_s Vw rms"]) > 0.005]
    lines.append(f"- Quality flags (no symmetric element size, Vw outside [0,1] by > 2 %, or mirror rms > 0.005): {', '.join(bad) if bad else 'none'}")
    open(os.path.join(out, "summary.md"), "w").write("\n".join(lines) + "\n")
    make_plots(rows, res, os.path.join(out, "plots"), drift is not None)
    print(f"\nWrote {out}/summary.csv, summary.md, track_scan/, maps/, plots/ ({len(rows)} variants)")


if __name__ == "__main__":
    main()
