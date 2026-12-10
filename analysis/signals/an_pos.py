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
A=load(); E=A["elmer"]; nm=E["names"]
rng=np.random.default_rng(12345)
res={}; curves={}
def recon(q,xc,thr,noise=None):
    if noise is not None: q=q+noise
    fired=q>thr
    n=fired.sum(1); Q=np.where(fired,q,0)
    with np.errstate(invalid="ignore",divide="ignore"):
        xcen=(Q*xc).sum(1)/Q.sum(1); xdig=(fired*xc).sum(1)/n
    return xcen,xdig,n
for c in ORDER:
    N,w,g=LAY[c]; p=w+g; xc=np.array([(k-(N-1)/2)*p for k in range(N)])
    cen=(E["case"]==c)&(E["position"]=="centre")
    qref=np.median(-E["q"][cen][np.arange(cen.sum()),(E["meta"][cen,nm.index("main_strip")]-1).astype(int),0])
    sel=np.where((E["case"]==c)&(E["position"]=="uniform_x"))[0]
    x0=E["meta"][sel,0]
    noise=rng.normal(0,1,(len(sel),N))   # same noise realisation for every solver (paired)
    for fr in (0.01,0.05,0.10):
        for sn in (0.0,0.01,0.02):
            key=f"{c}|thr{fr}|noise{sn}"; r={"qref":float(qref)}
            REC={}
            for m in M:
                q=-A[m]["q"][sel,:N,0]
                xr,xd,n=recon(q,xc,fr*qref,noise*sn*qref if sn>0 else None)
                ok=n>0; REC[m]=(xr,xd,n,ok)
                res_c=xr[ok]-x0[ok]; res_d=xd[ok]-x0[ok]
                a,b=np.quantile(res_c,[.16,.84])
                r[m]={"eff":float(ok.mean()),"rms_cen":float(np.sqrt(np.mean(res_c**2))),"sig_cen":float((b-a)/2),"bias_cen":float(np.mean(res_c)),
                      "rms_dig":float(np.sqrt(np.mean(res_d**2))),"f2":float((n[ok]>=2).mean()),"mean_n":float(n[ok].mean())}
            for m in M[1:]:
                ok=REC[m][3]&REC["elmer"][3]; d=REC[m][0][ok]-REC["elmer"][0][ok]
                r[m]["dx_med_abs_um"]=float(1e4*np.median(np.abs(d))); r[m]["dx_rms_um"]=float(1e4*np.sqrt(np.mean(d**2)))
                r[m]["dn_frac"]=float((REC[m][2][ok]!=REC["elmer"][2][ok]).mean())
            res[key]=r
            if fr==0.05 and sn==0.0:
                curves[c]={m:{"x0":x0.tolist(),"xrec":REC[m][0].tolist(),"n":REC[m][2].tolist()} for m in M}
json.dump(res,open("position.json","w"),indent=1); json.dump(curves,open("pos_curves.json","w"))
print("p/sqrt12 (digital, single strip) per layout:",{c:round((LAY[c][1]+LAY[c][2])/np.sqrt(12)*1e4) for c in ORDER},"um")
for fr in (0.01,0.05,0.10):
  for sn in (0.0,0.02):
    print(f"\n== thr {fr} of median centre Q, noise {sn}: rms residual centroid (um) E/N/P | digital E | f2 E/N/P | eff E/P | paired |dx| med N/P (um)")
    for c in ORDER:
        r=res[f"{c}|thr{fr}|noise{sn}"]
        print(c, "%5.0f/%5.0f/%5.0f | %5.0f | %.2f/%.2f/%.2f | %.3f/%.3f | %4.0f/%5.0f"%(1e4*r['elmer']['rms_cen'],1e4*r['nebem2']['rms_cen'],1e4*r['paraplate']['rms_cen'],1e4*r['elmer']['rms_dig'],
              r['elmer']['f2'],r['nebem2']['f2'],r['paraplate']['f2'],r['elmer']['eff'],r['paraplate']['eff'],r['nebem2']['dx_med_abs_um'],r['paraplate']['dx_med_abs_um']))
