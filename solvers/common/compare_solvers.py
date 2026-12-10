#!/usr/bin/env python3
"""Systematic comparison of the three weighting-field methods of the strip-layout study:
Elmer (FEM, reference), neBEM (BEM) and ComponentParallelPlate (analytic, infinite layers/strips).

    python3 common/compare_solvers.py [--root .] [--ref elmer]

Needs (from ./run.sh analyze):  results/<method>/summary.csv and track_scan/*.csv for at least two methods,
and the case folders cases/<method>/case_<ID>/ (centre-strip maps; refine/ for the mesh checks).
Every method is compared with the reference (Elmer). ParaPlate has no mesh (u = 0) and no side frame,
spacer or strip ends: its differences in the edge (r >= 4), spacer and strip-end variables are the
size of those effects, not a solver error; only the bulk variables test the field solvers.

Writes results/compare/:
  metrics_comparison.csv / .md   every analysis variable, Elmer vs neBEM, difference and relative difference
  mesh_check.csv / .md           centre-strip variables: production vs refined mesh for each solver (mesh
                                 uncertainty u), and the solver difference in units of the combined u
  map_differences.csv            centre-strip map differences by region and height (Vw absolute; Ew,y as a
                                 fraction of |Ew,y| at the strip centre), for Elmer-neBEM and for each
                                 solver's production-refine pair (the mesh-noise reference)
  plots/case_<ID>.png            profile overlays (Vw, Ew,y, plane signal across/along, centroid bias, sharing)
  plots/summary_vs_pitch.png     key variables vs pitch, both solvers
  plots/relative_differences.png relative difference per variable and case
  compare.md                     overview
"""
import argparse, csv, glob, json, os, re, sys, warnings
import numpy as np

warnings.filterwarnings("ignore", category=RuntimeWarning)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stripio import Map

S0 = 2.2
SOLVERS = (("elmer", "Elmer"), ("nebem", "neBEM"), ("paraplate", "ParaPlate"))
PRE = dict(SOLVERS)
COL = {"elmer": "#EB6834", "nebem": "#2A78D6", "paraplate": "#3A9E6F"}
MFC = {"elmer": None, "nebem": "white", "paraplate": None}
MARK = {"elmer": "o", "nebem": "o", "paraplate": "s"}


def read_csv(fn):
    return list(csv.DictReader(open(fn))) if os.path.exists(fn) else []


def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def case_geom(d):
    t = open(os.path.join(d, "RPCGeom.hh")).read()
    get = lambda name, ty="double": float(re.search(rf"constexpr\s+{ty}\s+{name}\s*=\s*([^;]+);", t).group(1))
    return int(get("nStrips", "int")), get("stripWidth"), get("stripGap")


# --------------------------------------------------------------------- centre-strip variables
def cs_metrics(M, w, p):
    """Variables that need only the centre-strip map (so they also exist for the refine runs)."""
    t, s, y = M.x, M.z, M.y
    iy0 = int(np.abs(y).argmin())
    sel = [int(np.abs(s - S0).argmin()), int(np.abs(s + S0).argmin())]
    vt = np.mean([M.V[:, iy0, i] for i in sel], axis=0)
    et = np.mean([M.Fy[:, iy0, i] for i in sel], axis=0)
    dw = np.mean([M.V[:, -1, i] - M.V[:, 0, i] for i in sel], axis=0)
    sym = lambda f, x: 0.5 * (np.interp(x, t, f) + np.interp(-x, t, f))
    pk, epk, dpk = sym(vt, 0), sym(et, 0), sym(dw, 0)
    pos = t >= 0
    def half(f):
        u, v = t[pos], f[pos] / f[pos][0]
        i = np.where(v >= 0.5)[0][-1]
        return u[i] + (u[i + 1] - u[i]) * (v[i] - 0.5) / (v[i] - v[i + 1]) if i + 1 < len(u) else u[i]
    ct = np.abs(t) < 0.15
    es = np.mean(M.Fy[ct, iy0, :], axis=0)
    ds = np.mean(M.V[ct, -1, :] - M.V[ct, 0, :], axis=0)
    plateau = 0.5 * (np.interp(S0, s, es) + np.interp(-S0, s, es))
    dplat = 0.5 * (np.interp(S0, s, ds) + np.interp(-S0, s, ds))
    return {"Vw centre (mid-gap)": pk, "Ew,y centre (mid-gap) [1/cm]": epk, "dW centre": dpk,
            "Vw strip edge / centre": sym(vt, w / 2) / pk, "Vw gap centre / centre": sym(vt, p / 2) / pk,
            "Vw at neighbour centre": sym(vt, p), "FWHM / pitch": 2 * half(vt) / p,
            "Ew,y over spacer / plateau": float(np.interp(0.0, s, es) / plateau),
            "dW at strip end (s=4.4) / plateau": 0.5 * (np.interp(4.4, s, ds) + np.interp(-4.4, s, ds)) / dplat}


# --------------------------------------------------------------------- map differences
def regions(M):
    X, Y, Z = np.meshgrid(M.x, M.y, M.z, indexing="ij")
    R = np.maximum(np.abs(X), np.abs(Z))
    reg = {"bulk (1.5<r<3.5)": (R > 1.5) & (R < 3.5), "outer band (3.5<=r<4.0)": (R >= 3.5) & (R < 4.0),
           "edge (r>=4.0)": R >= 4.0, "spacer vicinity (r<=1.0)": R <= 1.0, "all gas": np.ones_like(R, bool)}
    lev = {"all y": np.ones_like(Y, bool), "mid-gap": np.abs(Y) < 1e-9, "near glass |y|=0.1": np.abs(np.abs(Y) - 0.1) < 1e-6}
    return reg, lev


def map_diff(A, B, label, case, out):
    act = A.act & B.act
    reg, lev = regions(A)
    iy0 = int(np.abs(A.y).argmin()); ix0 = int(np.abs(A.x).argmin()); iz = int(np.abs(A.z - S0).argmin())
    escale = abs(A.Fy[ix0, iy0, iz])
    for rn, r in reg.items():
        for ln, l in lev.items():
            m = act & r & l
            if not m.any():
                continue
            dv = (A.V - B.V)[m]; de = (A.Fy - B.Fy)[m] / escale
            out.append({"case": case, "pair": label, "region": rn, "height": ln, "nodes": int(m.sum()),
                        "Vw rms": float(np.sqrt(np.mean(dv ** 2))), "Vw max|d|": float(np.abs(dv).max()),
                        "Ew,y rms / |Ew,y centre|": float(np.sqrt(np.mean(de ** 2))),
                        "Ew,y max|d| / |Ew,y centre|": float(np.abs(de).max())})


# --------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    ap.add_argument("--ref", default="elmer", choices=[s for s, _ in SOLVERS])
    a = ap.parse_args()
    R, REF = a.root, a.ref
    out = os.path.join(R, "results", "compare"); os.makedirs(os.path.join(out, "plots"), exist_ok=True)
    summ = {s: {r["id"]: r for r in read_csv(os.path.join(R, "results", s, "summary.csv"))} for s, _ in SOLVERS}
    meths = [s for s, _ in SOLVERS if summ[s]]
    others = [s for s in meths if s != REF]
    if REF not in meths or not others:
        sys.exit(f"need results/{REF}/summary.csv and at least one other method (./run.sh analyze)")
    allc = sorted(set().union(*(set(summ[s]) for s in meths)))
    withref = {m: sorted(set(summ[REF]) & set(summ[m])) for m in others}
    cmp_cases = sorted(set().union(*withref.values()))
    print("cases analysed: " + ", ".join(f"{PRE[s]} {sorted(summ[s])}" for s in meths))
    rp = PRE[REF]

    # ---- 1. every analysis variable (wide table: reference, each method, relative difference)
    skip = {"id", "n_strips", "width_cm", "gap_cm", "pitch_cm", "width/pitch", "RPC_ELEM_cm", "mesh", "symmetry_warning", "mirrored_strips"}
    mrows, rel = [], {}       # rel[(method, case, variable)] = %
    for c in cmp_cases:
        e = summ[REF][c]
        for k in e:
            if k in skip or k.startswith("Q3"):
                continue
            ve = num(e.get(k))
            if ve is None or not np.isfinite(ve):
                continue
            row = {"case": c, "variable": k, rp: ve}
            for m in others:
                vm = num(summ[m].get(c, {}).get(k))
                if vm is None or not np.isfinite(vm):
                    row[PRE[m]] = row[f"{PRE[m]}-{rp} [%]"] = ""
                    continue
                r_ = 100 * (vm - ve) / abs(ve) if abs(ve) > 1e-9 else float("nan")
                row[PRE[m]] = vm; row[f"{PRE[m]}-{rp} [%]"] = r_; rel[(m, c, k)] = r_
            mrows.append(row)
    if mrows:
        cols = ["case", "variable", rp] + [x for m in others for x in (PRE[m], f"{PRE[m]}-{rp} [%]")]
        with open(os.path.join(out, "metrics_comparison.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(mrows)

    # ---- 2. centre-strip variables: mesh checks and method difference
    mesh_rows, map_rows, csm = [], [], {}
    for c in allc:
        for s in meths:
            pre = PRE[s]
            d = os.path.join(R, "cases", s, f"case_{c}")
            if not os.path.exists(os.path.join(d, "RPCGeom.hh")):
                continue
            nS, w, g = case_geom(d); k = (nS + 1) // 2
            for tag, sub in (("prod", d), ("refine", os.path.join(d, "refine"))):
                f = os.path.join(sub, f"{pre}_weighting_top_strip{k}_XYZ.dat")
                if os.path.exists(f):
                    M = Map(f); csm[(c, s, tag)] = (M, cs_metrics(M, w, w + g))
            if (c, s, "prod") in csm and (c, s, "refine") in csm:
                map_diff(csm[(c, s, "refine")][0], csm[(c, s, "prod")][0], f"{pre} refine - prod", c, map_rows)
        if (c, REF, "prod") not in csm:
            continue
        uref = lambda var: (abs(csm[(c, REF, "refine")][1][var] - csm[(c, REF, "prod")][1][var]) if (c, REF, "refine") in csm else float("nan"))
        for m in others:
            if (c, m, "prod") not in csm:
                continue
            map_diff(csm[(c, REF, "prod")][0], csm[(c, m, "prod")][0], f"{rp} - {PRE[m]} (prod)", c, map_rows)
            for var in csm[(c, REF, "prod")][1]:
                ve, vm = csm[(c, REF, "prod")][1][var], csm[(c, m, "prod")][1][var]
                if m == "paraplate":
                    um = 0.0                                   # analytic: no mesh uncertainty
                else:
                    um = abs(csm[(c, m, "refine")][1][var] - csm[(c, m, "prod")][1][var]) if (c, m, "refine") in csm else float("nan")
                ue = uref(var); comb = np.sqrt(ue ** 2 + um ** 2); diff = vm - ve
                mesh_rows.append({"case": c, "method": PRE[m], "variable": var, f"{rp} prod": ve, "method prod": vm, "method-ref": diff,
                                  "rel diff [%]": 100 * diff / abs(ve) if abs(ve) > 1e-12 else float("nan"),
                                  f"u {rp} (refine-prod)": ue, "u method (refine-prod)": um,
                                  "|diff| / u combined": abs(diff) / comb if comb > 0 else float("nan")})
    for fn, rows in (("mesh_check.csv", mesh_rows), ("map_differences.csv", map_rows)):
        if rows:
            with open(os.path.join(out, fn), "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    # ---- 3. plots
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                         "grid.color": "#E5E4E0", "legend.frameon": False, "savefig.dpi": 150})
    for c in cmp_cases:
        here = [s for s in meths if c in summ[s]]
        scans = {s: {kind: read_csv(os.path.join(R, "results", s, "track_scan", f"{c}_{kind}.csv"))
                     for kind in ("across", "along_centre", "along_outer")} for s in here}
        fig, ax = plt.subplots(2, 3, figsize=(15, 8))
        for s in here:
            pre = PRE[s]
            if (c, s, "prod") in csm:
                M = csm[(c, s, "prod")][0]; iy0 = int(np.abs(M.y).argmin())
                sel = [int(np.abs(M.z - S0).argmin()), int(np.abs(M.z + S0).argmin())]
                ax[0, 0].plot(M.x, np.mean([M.V[:, iy0, i] for i in sel], axis=0), color=COL[s], label=pre)
                iyt = int(np.abs(M.y - 0.09).argmin())
                ax[0, 1].plot(M.x, np.mean([M.Fy[:, iyt, i] for i in sel], axis=0), color=COL[s], label=f"{pre} y=+0.09")
                ax[0, 1].plot(M.x, np.mean([M.Fy[:, iy0, i] for i in sel], axis=0), color=COL[s], ls="--", label=f"{pre} y=0")
            A = scans[s]["across"]
            if A:
                tt = np.array([float(r["t"]) for r in A])
                ax[0, 2].plot(tt, [float(r["Q_rel"]) for r in A], color=COL[s], label=pre)
                ax[1, 0].plot(tt, [float(r["bias"]) for r in A], color=COL[s], label=pre)
                ns = sum(1 for k in A[0] if k.startswith("share_"))
                for j in range(1, ns + 1):
                    ax[1, 2].plot(tt, [float(r[f"share_{j}"]) for r in A], color=COL[s], lw=1, alpha=0.8, label=pre if j == 1 else None)
            for kind, ls in (("along_centre", "-"), ("along_outer", "--")):
                L = scans[s][kind]
                if L:
                    ax[1, 1].plot([float(r["s"]) for r in L], [float(r["Q_rel"]) for r in L], color=COL[s], ls=ls,
                                  label=f"{pre} {'centre' if kind == 'along_centre' else 'outer'} strip")
        ttl = ["Vw of the centre strip (mid-gap, s=±2.2)", "Ew,y of the centre strip [1/cm]", "plane signal Q/Qbulk across the strips",
               "centroid bias [cm] vs track t", "Q/Qbulk along the strips", "share of each strip vs track t"]
        xl = ["t [cm]", "t [cm]", "t [cm]", "t [cm]", "s [cm]", "t [cm]"]
        for a_, tt_, xx in zip(ax.flat, ttl, xl):
            a_.set_title(tt_, loc="left", fontsize=10); a_.set_xlabel(xx); a_.legend(fontsize=7.5)
            a_.axvline(4.4, color="#8A8984", lw=0.8, ls="--"); a_.axvline(-4.4, color="#8A8984", lw=0.8, ls="--")
        e = summ[REF][c]
        fig.suptitle(f"{c}: N={e['n_strips']}, width {float(e['width_cm']):.3g} cm, gap {float(e['gap_cm']):.3g} cm   ("
                     + " | ".join(f"{PRE[s]}: {summ[s][c].get('mesh', '')[:45]}" for s in here) + ")", fontsize=9)
        fig.tight_layout(); fig.savefig(os.path.join(out, "plots", f"case_{c}.png")); plt.close(fig)

    keyvars = ["B1 plane signal Qbulk (dW sum, bulk mean)", "B5 centre strip FWHM / pitch", "B6 neighbour share at centre-strip centre",
               "B8 centroid rms error, inner cells [cm]", "E2 Q/Qbulk at outer strip edge (t=4.4)", "E3 edge_t90: last t with Q/Qbulk >= 0.9 [cm]",
               "E5 max |centroid bias| in outer cell [cm]", "S1 Q/Qbulk at s=4.4, outer strip"]
    fig, axs = plt.subplots(2, 4, figsize=(16, 7))
    for a_, k in zip(axs.flat, keyvars):
        for s in meths:
            cs = [c for c in allc if c in summ[s] and num(summ[s][c].get(k)) is not None]
            a_.plot([float(summ[s][c]["pitch_cm"]) for c in cs], [num(summ[s][c].get(k)) for c in cs], MARK[s], color=COL[s], ms=7,
                    mfc=MFC[s] or COL[s], mew=1.8, label=PRE[s])
        for c in summ[REF]:
            a_.annotate(c, (float(summ[REF][c]["pitch_cm"]), num(summ[REF][c].get(k)) or 0), xytext=(3, 3), textcoords="offset points", fontsize=7)
        a_.set_title(k, fontsize=9, loc="left"); a_.set_xlabel("pitch [cm]"); a_.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(out, "plots", "summary_vs_pitch.png")); plt.close(fig)
    fig, axs = plt.subplots(1, len(others), figsize=(7.5 * len(others), 0.42 * len(keyvars) + 2), squeeze=False, sharey=True)
    for a_, m in zip(axs[0], others):
        cs = withref[m]; width = 0.8 / max(1, len(cs))
        for i, c in enumerate(cs):
            a_.barh(np.arange(len(keyvars)) + i * width, [rel.get((m, c, k), np.nan) for k in keyvars], height=width, label=c)
        a_.set_yticks(np.arange(len(keyvars)) + 0.4 - width / 2); a_.set_yticklabels(keyvars, fontsize=8)
        a_.axvline(0, color="black", lw=0.8); a_.set_xlabel(f"({PRE[m]} − {rp}) / |{rp}|  [%]"); a_.legend(fontsize=8)
        a_.set_title(PRE[m] + (" (no frame/spacer/strip ends: edge rows = geometry effect)" if m == "paraplate" else ""), fontsize=9, loc="left")
    axs[0, 0].invert_yaxis()
    fig.tight_layout(); fig.savefig(os.path.join(out, "plots", "relative_differences.png")); plt.close(fig)

    # ---- 4. markdown
    L = [f"# {' / '.join(PRE[s] for s in meths)}: strip-layout study (reference {rp})", ""]
    for m in others:
        L.append(f"- {PRE[m]} vs {rp}: cases {', '.join(withref[m]) or 'none'}")
    L += ["", "## Meshes / models", "", "| case | " + " | ".join(PRE[s] for s in meths) + " |", "|---|" + "---|" * len(meths)]
    for c in allc:
        L.append(f"| {c} | " + " | ".join(summ[s].get(c, {}).get("mesh", "-") for s in meths) + " |")
    for m in others:
        cs = withref[m]
        if not cs:
            continue
        L += ["", f"## Key variables ({PRE[m]} − {rp}) / |{rp}| [%]", ""]
        if m == "paraplate":
            L += ["ParaPlate has infinite plates and strips: E/S/C variables measure the effect of the frame, spacer and strip ends.", ""]
        L += ["| variable | " + " | ".join(cs) + " |", "|---|" + "---|" * len(cs)]
        for k in keyvars:
            L.append(f"| {k} | " + " | ".join(f"{rel[(m, c, k)]:+.2f}" if (m, c, k) in rel else "-" for c in cs) + " |")
    if mesh_rows:
        L += ["", "## Centre strip: method difference vs mesh uncertainty", "",
              "u = |refine − prod| of each FEM/BEM method (needs `./run.sh <method> refine`; ParaPlate u = 0). "
              "Ratio > 2: the methods differ by more than their meshes explain.", "",
              f"| case | method | variable | {rp} | method | rel diff [%] | u {rp} | u method | ratio |", "|---|---|---|---|---|---|---|---|---|"]
        for r in mesh_rows:
            L.append(f"| {r['case']} | {r['method']} | {r['variable']} | {r[f'{rp} prod']:.5g} | {r['method prod']:.5g} | {r['rel diff [%]']:+.2f} | "
                     f"{r[f'u {rp} (refine-prod)']:.2g} | {r['u method (refine-prod)']:.2g} | {r['|diff| / u combined']:.2g} |")
    if map_rows:
        L += ["", "## Centre-strip map differences (mid-gap and near the glass)", "",
              "| case | pair | region | height | Vw rms | Ew,y rms / centre |", "|---|---|---|---|---|---|"]
        for r in map_rows:
            if r["height"] != "all y" and r["region"] != "all gas":
                L.append(f"| {r['case']} | {r['pair']} | {r['region']} | {r['height']} | {r['Vw rms']:.1e} | {r['Ew,y rms / |Ew,y centre|']:.2%} |")
    L += ["", "Files: metrics_comparison.csv (all variables), mesh_check.csv, map_differences.csv, plots/."]
    open(os.path.join(out, "compare.md"), "w").write("\n".join(L) + "\n")
    print(f"wrote {out}/compare.md, metrics_comparison.csv, mesh_check.csv, map_differences.csv, plots/")


if __name__ == "__main__":
    main()
