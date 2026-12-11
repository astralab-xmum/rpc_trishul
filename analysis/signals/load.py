import os as _os
# repository root (folder with CITATION.cff) and data folder ($RPC_DATA, default <repo>/data)
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_REPO = _HERE
while not _os.path.isfile(_os.path.join(_REPO, "CITATION.cff")) and _os.path.dirname(_REPO) != _REPO:
    _REPO = _os.path.dirname(_REPO)
DATA = _os.environ.get("RPC_DATA", _os.path.join(_REPO, "data"))
import numpy as np, pandas as pd
# events with no strip above threshold give NaN positions and times; they are dropped where the statistics are taken
np.seterr(invalid="ignore", divide="ignore")
import warnings; warnings.filterwarnings("ignore", message="Mean of empty slice")
D=DATA + "/study/analysis_v3/"
M=["elmer","nebem2","paraplate"]; NAME={"elmer":"Elmer","nebem2":"neBEM","paraplate":"ParaPlate"}
LAY={"V01":(3,2.8,0.2),"V02":(3,2.6,0.5),"V04":(5,1.6,0.2),"V06":(7,1.0,0.3),"V08":(9,0.8,0.2),"V07":(7,0.7,0.65)}
import os as _os
ORDER=_os.environ.get("ORDER","V01,V02,V04,V06,V08,V07").split(",")
POS=["centre","strip_edge","gap_centre","near_boundary","strip_end","spacer_edge","spacer_near"]
def load():
    A={m:np.load(D+f"agg_{m}.npz") for m in M}
    out={}
    for m,a in A.items():
        key=[f"{c}|{p}|{s}" for c,p,s in zip(a["case"],a["position"],a["seed"])]
        idx=np.argsort(key); out[m]={k:a[k][idx] for k in ("case","position","seed","meta","q","wf","have")}
        out[m]["key"]=np.array(key)[idx]; out[m]["names"]=list(a["meta_names"]); out[m]["tg"]=a["tgrid"]
    return out
