"""2D FEM model of the strip plane (fem2d.py) against the 3D Elmer and ParaPlate maps of the centre strip.
Profile of dVw = Vw(y=+0.1) - Vw(y=-0.1) across the strips at z = 2.25 cm.  -> val2d.json"""
import os as _os
# repository root (folder with CITATION.cff) and data folder ($RPC_DATA, default <repo>/data)
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_REPO = _HERE
while not _os.path.isfile(_os.path.join(_REPO, "CITATION.cff")) and _os.path.dirname(_REPO) != _REPO:
    _REPO = _os.path.dirname(_REPO)
DATA = _os.environ.get("RPC_DATA", _os.path.join(_REPO, "data"))
_os.chdir(_HERE)
import sys, json, numpy as np; sys.path.insert(0,_REPO + '/analysis/gapmodel'); sys.path.insert(0,_REPO + '/solvers/common')
from fem2d import *
from stripio import Map
CASES={"V01":(3,2.8,0.2),"V02":(3,2.6,0.5),"V04":(5,1.6,0.2),"V06":(7,1.0,0.3),"V07":(7,0.7,0.65),"V08":(9,0.8,0.2)}
P=DATA + "/study/cases/"
FILE={"Elmer":lambda c,C: P+f"elmer/case_{c}/Elmer_weighting_top_strip{C}_XYZ.dat",
      "ParaPlate":lambda c,C: P+f"paraplate/case_{c}/ParaPlate_weighting_top_strip{C}_XYZ.dat"}
out={}
for c,(n,w,g) in CASES.items():
    Cc=(n+1)//2
    def prof3(meth):
        m=Map(FILE[meth](c,Cc)); it=int(np.abs(m.y-0.1).argmin()); ib=int(np.abs(m.y+0.1).argmin())
        M=(m.V[:,it,:]-m.V[:,ib,:]).astype(float); Z=m.z
        iz=np.searchsorted(Z,2.25); t=(2.25-Z[iz-1])/(Z[iz]-Z[iz-1])
        return m.x,(1-t)*M[:,iz-1]+t*M[:,iz]
    xs=np.linspace(-4.5,4.5,181)
    res={'xs':xs.tolist()}
    for var in ['elmer','paraplate']:
        b,sol,m=solve_weighting(n,w,g,variant=var,h=0.05)
        res[var]=dVw(b,sol,xs).tolist()
    for meth in ['Elmer','ParaPlate']:
        X,pr=prof3(meth); res['3d_'+meth]=np.interp(xs,X,pr).tolist()
    e2=np.array(res['elmer']); e3=np.array(res['3d_Elmer']); p2=np.array(res['paraplate']); p3=np.array(res['3d_ParaPlate'])
    pl=e3[90]
    sel=np.abs(xs)<2.5
    print(c, 'plateau3D %.4f 2D %.4f | rms(2D-3D Elmer)/pl %.4f max %.4f | rms(2D-3D PP)/pl %.4f | gap: 3D E %.3f 2D E %.3f 3D PP %.3f 2D PP %.3f'%(
        pl, e2[90], np.sqrt(np.mean(((e2-e3)/pl)[sel]**2)), np.abs((e2-e3)/pl)[sel].max(), np.sqrt(np.mean(((p2-p3)/pl)[sel]**2)),
        np.interp(w/2+g/2,xs,e3)/pl, np.interp(w/2+g/2,xs,e2)/pl, np.interp(w/2+g/2,xs,p3)/pl, np.interp(w/2+g/2,xs,p2)/pl), flush=True)
    out[c]=res
json.dump(out,open('val2d.json','w'))
