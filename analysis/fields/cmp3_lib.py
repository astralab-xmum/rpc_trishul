"""Region-resolved accuracy of the weighting fields of Elmer, neBEM and ParaPlate (centre top strip of each
layout) against the finest Elmer mesh (s = 0.5, error 0.02-0.08 %).
Functions of cmp3.py, imported by the figure scripts."""
import os as _os
# repository root (folder with CITATION.cff) and data folder ($RPC_DATA, default <repo>/data)
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_REPO = _HERE
while not _os.path.isfile(_os.path.join(_REPO, "CITATION.cff")) and _os.path.dirname(_REPO) != _REPO:
    _REPO = _os.path.dirname(_REPO)
DATA = _os.environ.get("RPC_DATA", _os.path.join(_REPO, "data"))
import sys, os, json, numpy as np
sys.path.insert(0, _REPO + "/solvers/common"); sys.path.insert(0, _REPO + "/analysis/gapmodel")
from stripio import Map
import kernel as K
U = DATA + "/"; P = U + "study/cases/"
L = {"V01": (3, 2.8, 0.2, "0.280000"), "V02": (3, 2.6, 0.5, "0.216667"), "V04": (5, 1.6, 0.2, "0.266667"),
     "V06": (7, 1.0, 0.3, "0.333333"), "V08": (9, 0.8, 0.2, "0.200000"), "V07": (7, 0.7, 0.65, "0.233334")}
def paths(c):
    n, w, g, h = L[c]; C = (n + 1) // 2
    return {"ref": P + f"elmer_ladder_timed/case_{c}/s0.5/Elmer_weighting_top_strip{C}_XYZ.dat",
            "Elmer prod": P + f"elmer/case_{c}/Elmer_weighting_top_strip{C}_XYZ.dat",
            "Elmer s=1.4": P + f"elmer_ladder_timed/case_{c}/s1.4/Elmer_weighting_top_strip{C}_XYZ.dat",
            "neBEM aligned": P + f"nebem_v2/aligned_nohc_cell/case_{c}/solve_e{h}/neBEM_weighting_top_strip{C}_XYZ.dat",
            "ParaPlate": P + f"paraplate/case_{c}/ParaPlate_weighting_top_strip{C}_XYZ.dat"}
CACHE = _REPO + "/analysis/fields/cache/"; os.makedirs(CACHE, exist_ok=True)
def load(f):
    key = CACHE + f.replace("/", "_")[-120:] + ".npz"
    if not os.path.isfile(key):
        m = Map(f); np.savez(key, x=m.x, y=m.y, z=m.z, V=m.V.astype(np.float32), Fy=m.Fy.astype(np.float32), act=m.act)
    return dict(np.load(key))
def quantities(d):
    iy0 = int(np.abs(d["y"]).argmin()); it, ib = int(np.abs(d["y"] - 0.1).argmin()), int(np.abs(d["y"] + 0.1).argmin())
    return {"dVw": (d["V"][:, it, :] - d["V"][:, ib, :]).astype(float), "Vw0": d["V"][:, iy0, :].astype(float),
            "Ey0": -d["Fy"][:, iy0, :].astype(float)}
def regions(x, z, act, n, w, g):
    X, Z = np.meshgrid(x, z, indexing="ij"); ax_, az = np.abs(X), np.abs(Z)
    far_sp = np.maximum(ax_, az) > 0.85; ok = act
    R = {"strip plateau": ok & (ax_ < w / 2 - 0.15) & (az > 0.85) & (az < 4.0) & far_sp,
         "strip edges": ok & (np.abs(ax_ - w / 2) < 0.15) & (az < 4.0) & far_sp,
         "gap centre": ok & (np.abs(ax_ - (w / 2 + g / 2)) <= max(0.051, g / 2 - 0.15)) & (az < 4.0) & far_sp,
         "neighbour strips": ok & (ax_ > w / 2 + g + 0.15) & (ax_ < 4.2) & (az < 4.0) & far_sp,
         "near spacer": ok & (np.maximum(ax_, az) > 0.55) & (np.maximum(ax_, az) < 0.85) & (ax_ < w / 2 + g),
         "strip ends": ok & (az > 4.0) & (ax_ < w / 2)}
    return {k: v for k, v in R.items() if v.sum() > 20}
