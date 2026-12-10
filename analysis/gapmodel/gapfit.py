import os as _os
# repository root (folder with CITATION.cff) and data folder ($RPC_DATA, default <repo>/data)
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_REPO = _HERE
while not _os.path.isfile(_os.path.join(_REPO, "CITATION.cff")) and _os.path.dirname(_REPO) != _REPO:
    _REPO = _os.path.dirname(_REPO)
DATA = _os.environ.get("RPC_DATA", _os.path.join(_REPO, "data"))
_os.chdir(_HERE)
import sys, json, numpy as np; sys.path.insert(0,_REPO + '/analysis/gapmodel')
import kernel as K, fem2d
V=json.load(open('val2d.json')); res={}
arc=lambda s_: np.arccos(np.clip(2*s_-1,-1,1))/np.pi
for c,(n,w,g) in dict(V01=(3,2.8,0.2),V02=(3,2.6,0.5),V04=(5,1.6,0.2),V06=(7,1.0,0.3),V08=(9,0.8,0.2),V07=(7,0.7,0.65)).items():
    b,sol,m=fem2d.solve_weighting(n,w,g,variant='elmer',h=0.05)
    s=np.linspace(0.002,0.998,101); xg=w/2+s*g
    phi=fem2d.profile(b,sol,xg,fem2d.yMy+1e-7)
    xs=np.array(V[c]['xs']); e2=np.array(V[c]['elmer']); e3=np.array(V[c]['3d_Elmer']); p3=np.array(V[c]['3d_ParaPlate'])
    pa=K.strip_response(xs,w); pl=np.interp(0,xs,e2); sel=np.abs(xs)<2.5
    r=dict(s=s.tolist(),phi=phi.tolist(),w=w,g=g)
    for name,f in [('none',lambda s_:0*s_),('linear',None),('arccos',arc),('sag',lambda s_: arc(s_)-0.56*g*s_*(1-s_)),('fem',lambda s_: np.interp(s_,s,phi))]:
        corr=K.gap_correction(xs,w,g,phi=f)
        r[name]=dict(rms2=float(np.sqrt(np.mean(((pa+corr-e2)/pl)[sel]**2))),rms3=float(np.sqrt(np.mean(((pa+corr-e3)/pl)[sel]**2))),
                     gap3=float(np.interp(w/2+g/2,xs,pa+corr)/np.interp(w/2+g/2,xs,e3)-1), prof=(pa+corr).tolist())
    r['pp3_vs_e3_rms']=float(np.sqrt(np.mean(((p3-e3)/pl)[sel]**2)))
    res[c]=r
    print(c,'phi(.5)=%.3f'%np.interp(.5,s,phi),' '.join('%s %.4f/%.4f gap%+.3f'%(k,r[k]['rms2'],r[k]['rms3'],r[k]['gap3']) for k in ['none','linear','arccos','sag','fem']),flush=True)
json.dump(res,open('gapphi.json','w'))
