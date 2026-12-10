import os as _os
# repository root (folder with CITATION.cff) and data folder ($RPC_DATA, default <repo>/data)
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_REPO = _HERE
while not _os.path.isfile(_os.path.join(_REPO, "CITATION.cff")) and _os.path.dirname(_REPO) != _REPO:
    _REPO = _os.path.dirname(_REPO)
DATA = _os.environ.get("RPC_DATA", _os.path.join(_REPO, "data"))
_os.chdir(_HERE)
import numpy as np, json, sys; sys.path.insert(0,'.')
from load import *
A=load(); E=A["elmer"]; nm=E["names"]; out={}
for c in ORDER:
    N=LAY[c][0]
    cen=(E["case"]==c)&(E["position"]=="centre")
    qref=np.median(-E["q"][cen][np.arange(cen.sum()),(E["meta"][cen,nm.index("main_strip")]-1).astype(int),0])
    for p in ["centre","strip_edge","gap_centre"]:
        sel=(E["case"]==c)&(E["position"]==p)
        r={}
        for m in M:
            q=-A[m]["q"][sel,:N,0]
            for fr in (0.01,0.05,0.10):
                ns=(q>fr*qref).sum(1); r[f"{m}_f2_{fr}"]=float((ns>=2).mean()); r[f"{m}_eff_{fr}"]=float((ns>=1).mean())
            r[f"{m}_qsum_med"]=float(np.median(q.sum(1)))
        out[f"{c}|{p}"]=r
json.dump(out,open("cluster.json","w"),indent=1)
print("fraction of events with >=2 strips above 5% (E/N/P), and median summed charge ratio gap/centre (E,P)")
for c in ORDER:
    s=" | ".join("%s %.2f/%.2f/%.2f"%(p[:5],out[f"{c}|{p}"]["elmer_f2_0.05"],out[f"{c}|{p}"]["nebem2_f2_0.05"],out[f"{c}|{p}"]["paraplate_f2_0.05"]) for p in ["strip_edge","gap_centre"])
    print(c,s,"  sum gap/centre E %.3f P %.3f"%(out[f"{c}|gap_centre"]["elmer_qsum_med"]/out[f"{c}|centre"]["elmer_qsum_med"],out[f"{c}|gap_centre"]["paraplate_qsum_med"]/out[f"{c}|centre"]["paraplate_qsum_med"]))
