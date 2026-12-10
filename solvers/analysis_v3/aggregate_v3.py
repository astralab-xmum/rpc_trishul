#!/usr/bin/env python3
"""Pack the signal events of one campaign (default signals_v3) into compact files for the analysis.

  python3 analysis_v3/aggregate_v3.py [method ...]          (default: elmer nebem2 paraplate)

Reads cases/<method>/case_<ID>/<SIG_OUT>/<position>/paired/s<seed>/ (run.log, primaries.txt,
mip_signal_hybrid_ions_TopStrip<k>.dat) and writes analysis_v3/agg_<method>.npz with, per event:
  meta   : case, position, seed, x0, z0, Ey, alphaEff, vDrift, grid final size, seeds, dropped seeds,
           primaries, clusters, min/max primary y, runtime
  q      : per strip (all strips, padded to 9): Q_e, Q_ion, Q_total [fC] over the whole time window
  wf     : electron and ion current of the 3 strips nearest the track (main, left, right neighbour),
           resampled on a common grid 0..30 ns in 0.03 ns steps [fC/ns] (float32)
Read only: nothing in cases/ is changed. Uses all cores but two.
"""
import os, re, sys, glob, time
import numpy as np
from multiprocessing import Pool

K = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SIG = os.environ.get("SIG_OUT", "signals_v3")
OUT = os.path.join(K, "analysis_v3")
TG = np.arange(0.0, 30.0, 0.03)            # common time grid [ns]
NMAX = 9

def cases():
    c = {}
    for line in open(os.path.join(K, "cases.csv")):
        if line.startswith("#") or line.startswith("id,") or not line.strip(): continue
        i, n, w, g = line.strip().split(",")[:4]; c[i] = (int(n), float(w), float(g))
    return c
CASES = cases()

RX = {
    "x0z0": re.compile(r"MIP crosses the gap at x0 = ([-0-9.e+]+), z0 = ([-0-9.e+]+) cm"),
    "Ey": re.compile(r"^Ey=([-0-9.e+]+) V/cm\s+v_e=\(([-0-9.e+]+),([-0-9.e+]+),([-0-9.e+]+)\)"),
    "alpha": re.compile(r"alpha=([-0-9.e+]+) eta=([-0-9.e+]+) alphaEff=([-0-9.e+]+) /cm\s+tTransit=([-0-9.e+]+) ns"),
    "grid": re.compile(r"Grid final avalanche electrons = (-?\d+)"),
    "seeds": re.compile(r"Valid grid seed electrons \(status=-17\) = (\d+)"),
    "drop": re.compile(r"Seeds dropped in the last grid cell .* = (\d+)"),
    "heed": re.compile(r"clusters=(\d+)\s+rejected=(\d+)\s+primaries=(\d+)"),
    "rt": re.compile(r"\[timing\] TOTAL runtime = ([-0-9.e+]+) s"),
}

def parse_log(f):
    m = {}
    for line in open(f, errors="replace"):
        for k, r in RX.items():
            if k in m: continue
            s = r.search(line)
            if s: m[k] = s.groups()
    return m

def load_dat(f):
    a = np.loadtxt(f)                        # time I_total I_electron I_ion
    return a[:, 0], a[:, 2], a[:, 3]

def charge(t, i):
    return float(np.trapezoid(i, t)) if hasattr(np, "trapezoid") else float(np.trapz(i, t))

def one(job):
    m_, cid, pos, d = job
    n, w, g = CASES[cid]; p = w + g
    try:
        L = parse_log(os.path.join(d, "run.log"))
        x0, z0 = map(float, L["x0z0"])
        ey = float(L["Ey"][0]); vy = abs(float(L["Ey"][2]))
        al, et, ae, tt = map(float, L["alpha"])
        grid = int(L["grid"][0]); seeds = int(L.get("seeds", ("-1",))[0]); drop = int(L.get("drop", ("-1",))[0])
        ncl, nrej, npri = map(int, L["heed"]); rt = float(L.get("rt", ("nan",))[0])
        pr = np.loadtxt(os.path.join(d, "primaries.txt"), ndmin=2)
        ymin, ymax = (float(pr[:, 1].min()), float(pr[:, 1].max())) if pr.size else (np.nan, np.nan)
        q = np.full((NMAX, 3), np.nan, np.float64)
        cen = [(k - 1 - 0.5 * (n - 1)) * p for k in range(1, n + 1)]
        main = int(np.argmin([abs(x0 - c) for c in cen])) + 1
        wf = np.zeros((3, 2, TG.size), np.float32); have = np.zeros(3, bool)
        for k in range(1, n + 1):
            t, ie, ii = load_dat(os.path.join(d, f"mip_signal_hybrid_ions_TopStrip{k}.dat"))
            q[k - 1] = (charge(t, ie), charge(t, ii), charge(t, ie + ii))
            for j, kk in enumerate((main, main - 1, main + 1)):
                if kk == k:
                    wf[j, 0] = np.interp(TG, t, ie, right=0.0); wf[j, 1] = np.interp(TG, t, ii, right=0.0); have[j] = True
        meta = (x0, z0, ey, vy, ae, al, et, tt, grid, seeds, drop, npri, ncl, ymin, ymax, rt, main)
        return (cid, pos, int(os.path.basename(d)[1:]), meta, q, wf, have, None)
    except Exception as e:
        return (cid, pos, int(os.path.basename(d)[1:]), None, None, None, None, f"{d}: {e!r}")

META = ["x0", "z0", "Ey", "vDrift", "alphaEff", "alpha", "eta", "tTransit", "grid_final", "grid_seeds", "seeds_dropped",
        "primaries", "clusters", "ymin_primary", "ymax_primary", "runtime_s", "main_strip"]

def main():
    methods = sys.argv[1:] or ["elmer", "nebem2", "paraplate"]
    os.makedirs(OUT, exist_ok=True)
    for m in methods:
        t0 = time.time()
        jobs = []
        for cd in sorted(glob.glob(os.path.join(K, "cases", m, "case_*"))):
            cid = os.path.basename(cd)[5:]
            if cid not in CASES: continue
            for d in sorted(glob.glob(os.path.join(cd, SIG, "*", "paired", "s*"))):
                st = os.path.join(d, "status.txt")
                if not os.path.isfile(st) or not open(st).read().startswith("ok"): continue
                jobs.append((m, cid, d.split(os.sep)[-3], d))
        print(f"{m}: {len(jobs)} events", flush=True)
        with Pool(max(1, (os.cpu_count() or 4) - 2)) as P:
            res = P.map(one, jobs, chunksize=8)
        err = [r[-1] for r in res if r[-1]]
        res = [r for r in res if not r[-1]]
        np.savez_compressed(os.path.join(OUT, f"agg_{m}.npz"),
            case=np.array([r[0] for r in res]), position=np.array([r[1] for r in res]), seed=np.array([r[2] for r in res]),
            meta=np.array([r[3] for r in res], np.float64), meta_names=np.array(META),
            q=np.array([r[4] for r in res]), wf=np.array([r[5] for r in res]), have=np.array([r[6] for r in res]),
            tgrid=TG, sig_out=SIG)
        print(f"{m}: packed {len(res)} events, {len(err)} errors, {time.time()-t0:.0f} s -> analysis_v3/agg_{m}.npz", flush=True)
        for e in err[:5]: print("  ", e)

if __name__ == "__main__":
    main()
