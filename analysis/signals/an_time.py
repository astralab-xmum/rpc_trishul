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
A=load(); E=A["elmer"]; nm=E["names"]; tg=E["tg"]; dt=tg[1]-tg[0]
def shaper(I,tau):
    if tau==0: return I
    tt=np.arange(0,12*tau,dt); h=(tt/tau)**2*np.exp(-tt/tau); h/=h.sum()
    return np.apply_along_axis(lambda v: np.convolve(v,h)[:len(v)],1,I)
def cross(S,thr):
    """first crossing time of thr (array per event) by linear interpolation; nan if never"""
    out=np.full(len(S),np.nan)
    above=S>=thr[:,None]
    i=np.argmax(above,axis=1); ok=above[np.arange(len(S)),i]
    for k in np.where(ok&(i>0))[0]:
        j=i[k]; y0,y1=S[k,j-1],S[k,j]; out[k]=tg[j-1]+(thr[k]-y0)/(y1-y0)*dt
    return out
TAUS={"raw":0,"1 ns":0.5,"2 ns":1.0}
res={}
for fe,tau in TAUS.items():
    SH={m:shaper(-A[m]["wf"][:,0,0,:].astype(float),tau) for m in M}
    amp={m:SH[m].max(axis=1) for m in M}
    for c in ORDER:
        cen=(E["case"]==c)&(E["position"]=="centre")
        a50=np.median(amp["elmer"][cen])
        for p in POS:
            sel=np.where((E["case"]==c)&(E["position"]==p))[0]
            r={"amp_med":float(np.median(amp["elmer"][sel]))}
            for lab,fr in (("LE10",0.10),("LE03",0.03)):
                thr=np.full(len(sel),fr*a50)
                T={m:cross(SH[m][sel],thr) for m in M}
                ok=~np.isnan(T["elmer"]); r[lab+"_eff"]=float(ok.mean())
                t=T["elmer"][ok]; la=np.log(amp["elmer"][sel][ok])
                q16,q50,q84=np.quantile(t,[.16,.5,.84]); r[lab+"_t50"]=float(q50); r[lab+"_sig"]=float((q84-q16)/2); r[lab+"_rms"]=float(t.std())
                if ok.sum()>20:
                    cf=np.polyfit(la,t,2); rr=t-np.polyval(cf,la); a,b=np.quantile(rr,[.16,.84]); r[lab+"_sigwc"]=float((b-a)/2)
                for m in M[1:]:
                    both=ok&~np.isnan(T[m]); d=T[m][both]-T["elmer"][both]
                    tm=T[m][~np.isnan(T[m])]; a_,b_=np.quantile(tm,[.16,.84])
                    r[f"{m}_{lab}_dt_med"]=float(np.median(d)); r[f"{m}_{lab}_dt_iqr"]=float(np.subtract(*np.quantile(d,[.75,.25])))
                    r[f"{m}_{lab}_sig"]=float((b_-a_)/2); r[f"{m}_{lab}_eff"]=float((~np.isnan(T[m])).mean())
            # constant fraction 20%
            T={m:cross(SH[m][sel],0.2*amp[m][sel]) for m in M}
            t=T["elmer"]; q16,q50,q84=np.quantile(t[~np.isnan(t)],[.16,.5,.84]); r["CF20_t50"]=float(q50); r["CF20_sig"]=float((q84-q16)/2)
            for m in M[1:]:
                d=T[m]-T["elmer"]; d=d[~np.isnan(d)]; r[f"{m}_CF20_dt_med"]=float(np.median(d)); r[f"{m}_CF20_dt_iqr"]=float(np.subtract(*np.quantile(d,[.75,.25])))
                tm=T[m][~np.isnan(T[m])]; a_,b_=np.quantile(tm,[.16,.84]); r[f"{m}_CF20_sig"]=float((b_-a_)/2)
            # peak time
            tp={m:tg[np.argmax(SH[m][sel],axis=1)] for m in M}
            r["tpeak_med"]=float(np.median(tp["elmer"]))
            for m in M[1:]: r[f"{m}_tpeak_dt_med"]=float(np.median(tp[m]-tp["elmer"]))
            res[f"{fe}|{c}|{p}"]=r
json.dump(res,open("timing.json","w"),indent=1)
for fe in TAUS:
    print(f"\n== front end {fe}: Elmer sigma_t (ns) LE10 [walk-corr] / CF20 ; eff LE10 ; neBEM, ParaPlate median dt LE10 (ps) [IQR]")
    for c in ORDER:
        print(c," | ".join(f"{res[f'{fe}|{c}|{p}']['LE10_sig']:.2f}[{res[f'{fe}|{c}|{p}'].get('LE10_sigwc',np.nan):.2f}]/{res[f'{fe}|{c}|{p}']['CF20_sig']:.2f} e{res[f'{fe}|{c}|{p}']['LE10_eff']:.2f} N{1000*res[f'{fe}|{c}|{p}']['nebem2_LE10_dt_med']:+.0f}[{1000*res[f'{fe}|{c}|{p}']['nebem2_LE10_dt_iqr']:.0f}] P{1000*res[f'{fe}|{c}|{p}']['paraplate_LE10_dt_med']:+.0f}[{1000*res[f'{fe}|{c}|{p}']['paraplate_LE10_dt_iqr']:.0f}]" for p in POS[:3]))
