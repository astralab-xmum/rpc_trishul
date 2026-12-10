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
def feats(X):
    q=-X["q"][:,:,0]  # positive prompt electron charge per strip
    main=X["meta"][:,nm.index("main_strip")].astype(int)-1
    qh=q[np.arange(len(q)),main]; qs=np.nansum(q,axis=1)
    # largest neighbour
    qn=np.array([np.nanmax(np.r_[q[i,main[i]-1] if main[i]>0 else np.nan, q[i,main[i]+1] if main[i]+1<q.shape[1] and not np.isnan(q[i,main[i]+1]) else np.nan]) if True else 0 for i in range(len(q))])
    return dict(qh=qh,qs=qs,share=qh/qs,qn=qn)
F={m:feats(A[m]) for m in M}
res={}
for c in ORDER:
  for p in POS:
    sel=(E["case"]==c)&(E["position"]==p)
    r={"n":int(sel.sum()),"Ey":float(np.median(E["meta"][sel,nm.index("Ey")])),"aeff":float(np.median(E["meta"][sel,nm.index("alphaEff")])),
       "grid_med":float(np.median(E["meta"][sel,nm.index("grid_final")])),
       "E_qh_mean":float(F["elmer"]["qh"][sel].mean()),"E_qh_med":float(np.median(F["elmer"]["qh"][sel])),
       "E_qs_mean":float(F["elmer"]["qs"][sel].mean()),"E_share_med":float(np.median(F["elmer"]["share"][sel])),
       "E_qn_over_qh_med":float(np.median(F["elmer"]["qn"][sel]/F["elmer"]["qh"][sel])),
       "E_qh_rsd":float(F["elmer"]["qh"][sel].std()/F["elmer"]["qh"][sel].mean())}
    for m in M[1:]:
        d=F[m]["qh"][sel]/F["elmer"]["qh"][sel]-1; ds=F[m]["qs"][sel]/F["elmer"]["qs"][sel]-1
        dn=F[m]["qn"][sel]/F["elmer"]["qn"][sel]-1; dsh=F[m]["share"][sel]-F["elmer"]["share"][sel]
        r[m]={"dqh_med":100*float(np.median(d)),"dqh_iqr":100*float(np.subtract(*np.quantile(d,[.75,.25]))),"dqh_mean":100*float(d.mean()),
              "dqs_med":100*float(np.median(ds)),"dqn_med":100*float(np.median(dn)),"dshare_med":float(np.median(dsh)),
              "corr":float(np.corrcoef(F[m]["qh"][sel],F["elmer"]["qh"][sel])[0,1])}
    res[f"{c}|{p}"]=r
json.dump(res,open("charge.json","w"),indent=1)
print("Elmer hit-strip mean Qe (fC) / share / rsd")
print("lay  "+" ".join(f"{p[:11]:>22s}" for p in POS))
for c in ORDER: print(c,"  ".join(f"{res[c+'|'+p]['E_qh_mean']:6.2f} {res[c+'|'+p]['E_share_med']:5.3f} {res[c+'|'+p]['E_qh_rsd']:4.2f}" for p in POS))
for m in M[1:]:
    print("\n",NAME[m]," median paired dQ_hit % [IQR]")
    for c in ORDER: print(c,"  ".join(f"{res[c+'|'+p][m]['dqh_med']:+7.2f} [{res[c+'|'+p][m]['dqh_iqr']:.2f}]" for p in POS))
    print(NAME[m]," median paired dQ_sum %")
    for c in ORDER: print(c,"  ".join(f"{res[c+'|'+p][m]['dqs_med']:+7.2f}" for p in POS))
    print(NAME[m]," median paired d(share) (abs) and corr")
    for c in ORDER: print(c,"  ".join(f"{res[c+'|'+p][m]['dshare_med']:+.4f} {res[c+'|'+p][m]['corr']:.4f}" for p in POS))
print("\nfield per position (Elmer drift map used in the signals):")
for p in POS: print(p, res['V01|'+p]['Ey'], res['V01|'+p]['aeff'], res['V01|'+p]['grid_med'])
