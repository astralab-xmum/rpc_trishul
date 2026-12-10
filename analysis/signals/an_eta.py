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
C=json.load(open("pos_curves.json"))
def calib(x0,xr,p):
    """response f(x0)=E[xrec|x0] on bins, made monotonic; returns function xrec->x0"""
    b=np.linspace(0,p/2,26); xc=0.5*(b[1:]+b[:-1]); f=np.array([np.mean(xr[(x0>=b[i])&(x0<b[i+1])]) for i in range(25)])
    f=np.maximum.accumulate(np.nan_to_num(f,nan=0.0))
    # add end points
    xc=np.r_[0,xc,p/2]; f=np.r_[min(f[0],0),f,max(f[-1],p/2)]
    # invert: unique f values -> mean x0
    fu,inv=np.unique(np.round(f,6),return_inverse=True); xm=np.array([xc[inv==k].mean() for k in range(len(fu))])
    return lambda v: np.interp(v,fu,xm), (xc,f)
out={}
for c in ORDER:
    N,w,g=LAY[c]; p=w+g
    d={m:{k:np.array(v,float) for k,v in C[c][m].items()} for m in M}
    x0=d["elmer"]["x0"]; ok=~np.isnan(d["elmer"]["xrec"])&~np.isnan(d["paraplate"]["xrec"])&~np.isnan(d["nebem2"]["xrec"])
    r={}
    # split events: even seeds build calibration, odd seeds test (independent halves)
    idx=np.arange(len(x0)); tr=ok&(idx%2==0); te=ok&(idx%2==1)
    for cal in M:
        g_,curve=calib(x0[tr],d[cal]["xrec"][tr],p)
        xc_=g_(d["elmer"]["xrec"][te]); res=xc_-x0[te]
        r[f"E_events_cal_{cal}"]={"rms_um":float(1e4*np.sqrt(np.mean(res**2))),"bias_um":float(1e4*np.mean(res)),
            "rms_um_shared":float(1e4*np.sqrt(np.mean(res[(np.array(d['elmer']['n'])[te]>=2)]**2))) if (np.array(d['elmer']['n'])[te]>=2).any() else None}
        r[f"curve_{cal}"]=[curve[0].tolist(),curve[1].tolist()]
    out[c]=r
    print(c, "  ".join(f"cal {NAME[m]}: rms {r['E_events_cal_'+m]['rms_um']:.0f} bias {r['E_events_cal_'+m]['bias_um']:+.0f} rms(2-strip) {r['E_events_cal_'+m]['rms_um_shared'] or 0:.0f}" for m in M))
json.dump(out,open("eta.json","w"),indent=1)
