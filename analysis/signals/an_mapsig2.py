import os as _os
# repository root (folder with CITATION.cff) and data folder ($RPC_DATA, default <repo>/data)
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_REPO = _HERE
while not _os.path.isfile(_os.path.join(_REPO, "CITATION.cff")) and _os.path.dirname(_REPO) != _REPO:
    _REPO = _os.path.dirname(_REPO)
DATA = _os.environ.get("RPC_DATA", _os.path.join(_REPO, "data"))
_os.chdir(_HERE)
import numpy as np, json, sys; sys.path.insert(0,_REPO + '/analysis/signals')
from load import *
from scipy.interpolate import RegularGridInterpolator as RGI
src=open(_REPO + "/analysis/fields/cmp3.py").read().split("out = {}")[0]; exec(src)
ch=json.load(open(_REPO + "/analysis/signals/charge.json"))
PP={"centre":lambda w,g:(0,2.25),"strip_edge":lambda w,g:(w/2,2.25),"gap_centre":lambda w,g:(w/2+g/2,2.25),"strip_end":lambda w,g:(0,4.15),"spacer_edge":lambda w,g:(0,0.65),"spacer_near":lambda w,g:(0,0.85)}
aeff=60.2133
for wtype in ("dVw","Ew_anode","Ew_weighted"):
  res={}
  for c in ORDER:
    n,w,g,h=L[c]; pth=paths(c)
    mp={"elmer":load(pth["Elmer prod"]),"nebem2":load(pth["neBEM aligned"]),"paraplate":load(pth["ParaPlate"])}
    y=mp["elmer"]["y"]
    def val(d,x,z):
        if wtype=="dVw": A_=(d["V"][:,-1,:]-d["V"][:,0,:]).astype(float)
        elif wtype=="Ew_anode": A_=-d["Fy"][:,-2,:].astype(float)
        else:
            wt=np.exp(aeff*(d["y"]-d["y"][-1])); wt/=wt.sum(); A_=np.tensordot(-d["Fy"].astype(float),wt,axes=([1],[0]))
        return float(RGI((d["x"],d["z"]),A_)((x,z)))
    for p,fn in PP.items():
        x,z=fn(w,g); ve=val(mp["elmer"],x,z)
        for m in M[1:]: res.setdefault(m,[]).append((100*(val(mp[m],x,z)/ve-1),ch[f"{c}|{p}"][m]["dqh_med"]))
  for m in M[1:]:
    a=np.array(res[m]); k=np.polyfit(a[:,0],a[:,1],1); r=np.corrcoef(a[:,0],a[:,1])[0,1]
    print(wtype,NAME[m],"slope %.3f r %.4f rms(sig-map) %.2f max %.2f"%(k[0],r,np.sqrt(np.mean((a[:,1]-a[:,0])**2)),np.max(np.abs(a[:,1]-a[:,0]))))
