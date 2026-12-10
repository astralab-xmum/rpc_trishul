#!/usr/bin/env python3
"""Convergence analysis of the neBEM ladders (nebem/run_v2.sh ladder / conv), run on the machine with the maps.

    python3 common/ladder_analysis.py            -> cases/nebem_v2/ladder_metrics.csv (+ printed table)

For every centre-strip map in cases/nebem_v2/<variant>/case_<ID>/solve_e<h>/ it computes, against the
refined Elmer map (production Elmer if there is no refined one) and against the finest map of the same
variant and layout ("self", a reference-free check):

  L2_s, band_s   rms of the error in dVw = Vw(y=+0.1) - Vw(y=-0.1), i.e. on the glass surfaces,
                 over |x| < 2.5, 1 < |z| < 4 cm, and within 0.15 cm of a strip edge (%, of the plateau)
  L2_i, band_i   the same for dVw between y = +-0.05 cm (inside the gas)
  L2_m, band_m   the same for Vw at mid-gap (y = 0), relative to the plateau of Vw(0)
  ripple         rms over the edge band of (surface error - interior error): the part of the surface error that
                 comes from the piecewise-constant panel charge next to the evaluation point
  self_s, self_m L2_s and L2_m of the difference to the finest map of the ladder
and, from the geometry, the true numbers of elements across the strip (m) and the gap (n_gap) and the sizes of
the two elements that meet at the strip edge (h_in, h_out). For the uniform ladder (aligned_nohc_cell) the grid
is the aligned grid subdivided to cells <= h; for neBEM's own meshing (aligned_nohc) floor(L / e) elements.
"""
import csv, glob, math, os, re, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from stripio import Map

V2 = os.path.join(ROOT, "cases", "nebem_v2")


def layouts():
    out = {}
    for row in csv.reader(open(os.path.join(ROOT, "cases.csv"))):
        if not row or row[0].startswith("#") or not row[0].strip().startswith("V"): continue
        try: out[row[0].strip()] = (int(row[1]), float(row[2]), float(row[3]))
        except (ValueError, IndexError): pass
    return out


def lines(n, w, g):
    p = w + g; b = {-5.0, 5.0, -4.5, 4.5, -0.55, 0.55}
    for i in range(n):
        c = (i - (n - 1) / 2) * p; b |= {round(c - w / 2, 7), round(c + w / 2, 7)}
    return sorted(b)


def edge_elements(n, w, g, h, uniform):
    """elements across the centre strip and the first gap, and sizes at the strip edge x = w/2"""
    b = lines(n, w, g); segs = []
    for a, c in zip(b, b[1:]):
        L = c - a
        k = max(1, math.ceil(L / h - 1e-9)) if uniform else max(1, int(L / h))
        segs += [(a + L * i / k, a + L * (i + 1) / k) for i in range(k)]
    m = sum(1 for a, c in segs if a >= -w / 2 - 1e-9 and c <= w / 2 + 1e-9)
    ng = sum(1 for a, c in segs if a >= w / 2 - 1e-9 and c <= w / 2 + g + 1e-9)
    hin = [c - a for a, c in segs if abs(c - w / 2) < 1e-7][0]
    hout = [c - a for a, c in segs if abs(a - w / 2) < 1e-7][0]
    return m, ng, hin, hout


def planes(mp, y):
    it, ib = int(np.abs(mp.y - y).argmin()), int(np.abs(mp.y + y).argmin())
    return (mp.V[:, it, :] - mp.V[:, ib, :]).astype(float)


def main():
    L = layouts(); rows = []
    for var in ("aligned_nohc_cell", "aligned_nohc"):
        for cdir in sorted(glob.glob(os.path.join(V2, var, "case_V*"))):
            cid = os.path.basename(cdir)[5:]
            if cid not in L: continue
            n, w, g = L[cid]; C = (n + 1) // 2
            sols = []
            for sd in glob.glob(os.path.join(cdir, "solve_e*")):
                f = os.path.join(sd, f"neBEM_weighting_top_strip{C}_XYZ.dat")
                if os.path.isfile(f): sols.append((float(sd.split("solve_e")[1]), f))
            if not sols: continue
            sols.sort(reverse=True)
            ref = os.path.join(ROOT, "cases", "elmer", f"case_{cid}", "refine", f"Elmer_weighting_top_strip{C}_XYZ.dat")
            reftag = "refined"
            if not os.path.isfile(ref):
                ref = os.path.join(ROOT, "cases", "elmer", f"case_{cid}", f"Elmer_weighting_top_strip{C}_XYZ.dat"); reftag = "production"
            E = Map(ref)
            X, Z = np.meshgrid(E.x, E.z, indexing="ij"); act = E.act[:, int(np.abs(E.y).argmin()), :]
            cen = act & (np.abs(X) < 2.5) & (np.abs(Z) > 1) & (np.abs(Z) < 4)
            edges = np.array([(k - (n - 1) / 2) * (w + g) + s * w / 2 for k in range(n) for s in (-1, 1)])
            band = cen & (np.min(np.abs(X[..., None] - edges[None, None, :]), axis=-1) < 0.15)
            ix, iz = int(np.abs(E.x).argmin()), int(np.abs(E.z - 2.25).argmin())
            qE = {"s": planes(E, 0.1), "i": planes(E, 0.05), "m": E.V[:, int(np.abs(E.y).argmin()), :].astype(float)}
            pl = {k: v[ix, iz] for k, v in qE.items()}
            maps = {h: Map(f) for h, f in sols}
            q = {h: {"s": planes(mp, 0.1), "i": planes(mp, 0.05), "m": mp.V[:, int(np.abs(mp.y).argmin()), :].astype(float)}
                 for h, mp in maps.items()}
            hf = min(q)
            rms = lambda a, msk: 100 * float(np.sqrt(np.mean(a[msk] ** 2)))
            for h, _ in sols:
                e = {k: (q[h][k] - qE[k]) / pl[k] for k in qE}
                m, ng, hin, hout = edge_elements(n, w, g, h, var.endswith("_cell"))
                nel = ""
                for sd in glob.glob(os.path.join(cdir, "solve_e*")):
                    if abs(float(sd.split("solve_e")[1]) - h) < 1e-9:
                        lg = os.path.join(sd, f"step2_top{C}.log")
                        t = open(lg, errors="ignore").read() if os.path.isfile(lg) else ""
                        mm = re.findall(r"Final number of elements: (\d+)", t); nel = mm[-1] if mm else ""
                rows.append(dict(variant=var, id=cid, h=h, elements=nel, m=m, n_gap=ng, h_in=round(hin, 4), h_out=round(hout, 4),
                                 L2_s=rms(e["s"], cen), band_s=rms(e["s"], band), L2_i=rms(e["i"], cen), band_i=rms(e["i"], band),
                                 L2_m=rms(e["m"], cen), band_m=rms(e["m"], band), ripple=rms(e["s"] - e["i"], band),
                                 self_s=rms((q[h]["s"] - q[hf]["s"]) / pl["s"], cen), self_m=rms((q[h]["m"] - q[hf]["m"]) / pl["m"], cen),
                                 ref=reftag))
    out = os.path.join(V2, "ladder_metrics.csv")
    with open(out, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0])); wr.writeheader()
        for r in rows: wr.writerow({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})
    print(f"{'variant':18s} {'id':4s} {'h':>7s} {'N':>6s} {'m':>3s} {'ng':>3s} {'h_in':>6s} {'h_out':>6s} "
          f"{'L2_s':>6s} {'band_s':>6s} {'L2_i':>6s} {'band_i':>6s} {'L2_m':>6s} {'band_m':>6s} {'ripple':>6s} {'self_s':>6s} {'self_m':>6s}")
    for r in rows:
        print(f"{r['variant']:18s} {r['id']:4s} {r['h']:7.4f} {r['elements']:>6s} {r['m']:3d} {r['n_gap']:3d} {r['h_in']:6.3f} {r['h_out']:6.3f} "
              + " ".join(f"{r[k]:6.3f}" for k in ("L2_s", "band_s", "L2_i", "band_i", "L2_m", "band_m", "ripple", "self_s", "self_m")))
    print("->", out)


if __name__ == "__main__":
    main()
