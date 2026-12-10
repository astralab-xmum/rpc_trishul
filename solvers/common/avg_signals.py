#!/usr/bin/env python3
"""Average the paired-seed waveforms of the three solvers (read-only on cases/).

    python3 common/avg_signals.py            # all cases and positions found
    python3 common/avg_signals.py V04        # one case

For every case / position, uses the seeds that finished (status ok) for Elmer, neBEM and ParaPlate,
and averages the hit-strip and neighbour-strip currents (total, electron, ion) over those events.
Writes $AVG_OUT (default results/avg_signals)/<ID>_<position>.npz plus one run.log per solver
(logs/<ID>_<position>_<solver>.log).
"""
import os, sys, glob, re, shutil, numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NEBEM_DIR = os.environ.get("NEBEM_SIG_DIR", "nebem")   # nebem2: aligned neBEM study
OUT = os.environ.get("AVG_OUT", "results/avg_signals" + ("" if NEBEM_DIR == "nebem" else "_" + NEBEM_DIR)); os.makedirs(OUT + "/logs", exist_ok=True)
SOLV = {"Elmer": "elmer", "neBEM": NEBEM_DIR, "ParaPlate": "paraplate"}
only = set(sys.argv[1:])

def ok(d):
    try: return open(os.path.join(d, "status.txt")).read().startswith("ok")
    except OSError: return False

def label_of(f):
    m = re.search(r"electrode (\S+)", open(f).readline()); return m.group(1) if m else None

for cdir in sorted(glob.glob(f"{ROOT}/cases/elmer/case_*")):
    ID = cdir.rsplit("_", 1)[1]
    if only and ID not in only: continue
    for pdir in sorted(glob.glob(f"{cdir}/signals/*/paired")):
        pos = pdir.split("/")[-2]
        seeds = None
        for s in SOLV.values():
            d = f"{ROOT}/cases/{s}/case_{ID}/signals/{pos}/paired"
            have = {os.path.basename(x) for x in glob.glob(d + "/s*") if ok(x)}
            seeds = have if seeds is None else seeds & have
        seeds = sorted(seeds or [])
        if not seeds: print(f"{ID} {pos}: no common seeds"); continue
        e0 = f"{ROOT}/cases/elmer/case_{ID}/signals/{pos}/paired/{seeds[0]}"
        hit = label_of(e0 + "/mip_signal_hybrid_ions.dat")
        k = int(re.sub(r"\D", "", hit)); nstr = len(glob.glob(e0 + "/mip_signal_hybrid_ions_TopStrip*.dat"))
        nb = f"TopStrip{k + 1}" if k + 1 <= nstr else f"TopStrip{k - 1}"
        res = {"t": None, "seeds": np.array(seeds), "hit": hit, "neighbour": nb}
        for name, s in SOLV.items():
            for tag, lab in (("hit", hit), ("nb", nb)):
                arr = []
                for sd in seeds:
                    a = np.loadtxt(f"{ROOT}/cases/{s}/case_{ID}/signals/{pos}/paired/{sd}/mip_signal_hybrid_ions_{lab}.dat")
                    arr.append(a[:, 1:4]); res["t"] = a[:, 0]
                arr = np.array(arr)                       # events x time x (tot, e, ion)
                res[f"{name}_{tag}_mean"] = arr.mean(0); res[f"{name}_{tag}_sem"] = arr.std(0, ddof=1) / np.sqrt(len(arr))
                res[f"{name}_{tag}_Qe"] = np.trapz(arr[:, :, 1], res["t"], axis=1)   # per-event prompt charge
            src = f"{ROOT}/cases/{s}/case_{ID}/signals/{pos}/paired/{seeds[0]}/run.log"
            if os.path.exists(src): shutil.copy(src, f"{OUT}/logs/{ID}_{pos}_{name}.log")
        np.savez_compressed(f"{OUT}/{ID}_{pos}.npz", **res)
        print(f"{ID} {pos}: {len(seeds)} common events, hit {hit}, neighbour {nb}")
print("->", OUT)
