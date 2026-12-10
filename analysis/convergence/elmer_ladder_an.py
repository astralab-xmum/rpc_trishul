"""Elmer 3D ladder: successive changes, observed order, Richardson error estimate; neBEM production vs finest Elmer."""
import os as _os
# repository root (folder with CITATION.cff) and data folder ($RPC_DATA, default <repo>/data)
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_REPO = _HERE
while not _os.path.isfile(_os.path.join(_REPO, "CITATION.cff")) and _os.path.dirname(_REPO) != _REPO:
    _REPO = _os.path.dirname(_REPO)
DATA = _os.environ.get("RPC_DATA", _os.path.join(_REPO, "data"))
_os.chdir(_HERE)
import sys, json, numpy as np
sys.path.insert(0, _REPO + "/solvers/common")
from stripio import Map
U = DATA + "/study/cases/"
L = {"V01": (3, 2.8, 0.2, 2, "0.280000"), "V02": (3, 2.6, 0.5, 2, "0.216667"), "V04": (5, 1.6, 0.2, 3, "0.266667"), "V06": (7, 1.0, 0.3, 4, "0.333333"), "V08": (9, 0.8, 0.2, 5, "0.200000"), "V07": (7, 0.7, 0.65, 4, "0.233334")}
S = ["1.4", "1.0", "0.7", "0.5"]
out = {}
for c, (n, w, g, C, hp) in L.items():
    M = {s: Map(U + f"elmer_ladder_timed/case_{c}/s{s}/Elmer_weighting_top_strip{C}_XYZ.dat") for s in S}
    R = Map(U + f"elmer/case_{c}/refine/Elmer_weighting_top_strip{C}_XYZ.dat")
    Nb = Map(U + f"nebem_v2/aligned_nohc_cell/case_{c}/solve_e{hp}/neBEM_weighting_top_strip{C}_XYZ.dat")
    F = M["0.5"]; X, Z = np.meshgrid(F.x, F.z, indexing="ij"); act = F.act[:, 10, :]
    cen = act & (np.abs(X) < 2.5) & (np.abs(Z) > 1) & (np.abs(Z) < 4)
    edges = np.array([(k - (n - 1) / 2) * (w + g) + s * w / 2 for k in range(n) for s in (-1, 1)])
    band = cen & (np.min(np.abs(X[..., None] - edges[None, None, :]), axis=-1) < 0.15)
    q = lambda m: {"s": (m.V[:, -1, :] - m.V[:, 0, :]).astype(float), "m": m.V[:, 10, :].astype(float)}
    Q = {s: q(m) for s, m in M.items()}; iz = int(np.abs(F.z - 2.25).argmin())
    pl = {k: v[50, iz] for k, v in Q["0.5"].items()}
    r = lambda a, mk: 100 * float(np.sqrt(np.mean(a[mk] ** 2)))
    res = {"changes": {}, "vs_finest": {}}
    for a, b in zip(S, S[1:]):
        d = {k: (Q[b][k] - Q[a][k]) / pl[k] for k in pl}
        res["changes"][f"{a}->{b}"] = {"s": r(d["s"], cen), "s_band": r(d["s"], band), "m": r(d["m"], cen), "m_band": r(d["m"], band)}
    for s in S[:-1]:
        d = {k: (Q[s][k] - Q["0.5"][k]) / pl[k] for k in pl}
        res["vs_finest"][s] = {"s": r(d["s"], cen), "m": r(d["m"], cen)}
    est = {}
    for key in ("s", "s_band", "m", "m_band"):
        d1 = res["changes"]["1.0->0.7"][key]; d2 = res["changes"]["0.7->0.5"][key]
        p = float(np.log(d1 / d2) / np.log(1.4)); rr = 1 / 1.4 ** p
        e05 = d2 * rr / (1 - rr); est[key] = {"order": p, "err_s0.5": e05, "err_s0.7": e05 + d2}
    res["richardson"] = est
    for nm, m in (("refined_mesh", R), ("nebem_production", Nb)):
        qq = q(m); d = {k: (qq[k] - Q["0.5"][k]) / pl[k] for k in pl}
        res[nm] = {"s": r(d["s"], cen), "s_band": r(d["s"], band), "m": r(d["m"], cen), "m_band": r(d["m"], band)}
    out[c] = res
    print(f"== {c}")
    for k, v in res["changes"].items(): print(f"  change {k}: surface {v['s']:.4f} (band {v['s_band']:.4f})  mid-gap {v['m']:.4f} (band {v['m_band']:.4f})")
    for k, v in est.items(): print(f"  {k:7s}: order {v['order']:.2f}, est. error s=0.5 {v['err_s0.5']:.4f}%, s=0.7 {v['err_s0.7']:.4f}%")
    for nm in ("refined_mesh", "nebem_production"):
        v = res[nm]; print(f"  {nm} vs Elmer s=0.5: surface {v['s']:.3f} (band {v['s_band']:.3f})  mid-gap {v['m']:.3f} (band {v['m_band']:.3f})")
json.dump(out, open("elmer_ladder.json", "w"), indent=1)
