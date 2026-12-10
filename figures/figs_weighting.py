import os as _os
# repository root (folder with CITATION.cff) and data folder ($RPC_DATA, default <repo>/data)
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_REPO = _HERE
while not _os.path.isfile(_os.path.join(_REPO, "CITATION.cff")) and _os.path.dirname(_REPO) != _REPO:
    _REPO = _os.path.dirname(_REPO)
DATA = _os.environ.get("RPC_DATA", _os.path.join(_REPO, "data"))
_os.chdir(_HERE)
_os.makedirs(_REPO + "/figures/out", exist_ok=True)
import sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0,_REPO + "/analysis/gapmodel"); sys.path.insert(0,_REPO + "/solvers/common"); import kernel as K
src=open(_REPO + "/analysis/fields/cmp3.py").read().split("out = {}")[0]; exec(src)
plt.rcParams.update({"font.family":"serif","font.serif":["Latin Modern Roman","DejaVu Serif"],"mathtext.fontset":"cm","font.size":9,"axes.labelsize":9.5,"xtick.labelsize":8.5,"ytick.labelsize":8.5,
 "axes.spines.top":True,"axes.spines.right":True,"xtick.direction":"in","ytick.direction":"in","xtick.top":True,"ytick.right":True})
C={"ref":"#1F1F2E","Elmer prod":"#8C8C8C","neBEM aligned":"#257DE0","ParaPlate":"#F47230","ParaPlate + gap model":"#1E7B4A"}
LS={"ref":"-","Elmer prod":"-","neBEM aligned":"--","ParaPlate":"-","ParaPlate + gap model":"-."}
LAB={"ref":"Elmer, finest mesh (reference)","Elmer prod":"Elmer, production mesh","neBEM aligned":"neBEM, production","ParaPlate":"ParaPlate","ParaPlate + gap model":"ParaPlate + gap correction"}
order=["V01","V04","V08","V06","V02","V07"]
fig=plt.figure(figsize=(7.4,3.7)); gs=fig.add_gridspec(5,3,height_ratios=[2.2,1.1,0.5,2.2,1.1],hspace=0.07,wspace=0.16)
for k,c in enumerate(order):
    n,w,g,h=L[c]; pth=paths(c); r,col=divmod(k,3)
    a=fig.add_subplot(gs[3*r,col]); b=fig.add_subplot(gs[3*r+1,col],sharex=a)
    ref=load(pth["ref"]); x=ref["x"]; iz=int(np.abs(ref["z"]-2.25).argmin()); ix0=int(np.abs(x).argmin())
    q=lambda d:(d["V"][:,-1,iz]-d["V"][:,0,iz]).astype(float)
    R=q(ref); pl=R[ix0]
    arc=lambda s_: np.arccos(np.clip(2*s_-1,-1,1))/np.pi
    corr=K.gap_correction(x,w,g,phi=lambda s_: arc(s_)-0.56*g*s_*(1-s_))
    cur={"ref":R,"Elmer prod":q(load(pth["Elmer prod"])),"neBEM aligned":q(load(pth["neBEM aligned"])),"ParaPlate":q(load(pth["ParaPlate"]))}
    cur["ParaPlate + gap model"]=cur["ParaPlate"]+corr
    for kk in range(n):
        xc=(kk-(n-1)/2)*(w+g)
        for ax in (a,b): ax.axvspan(xc-w/2,xc+w/2,color="#f6e7c8" if kk==(n-1)//2 else "#efefef",lw=0,zorder=0)
    for s,v in cur.items():
        a.plot(x,v/pl,color=C[s],ls=LS[s],lw=1.4 if s!="ref" else 1.8,label=LAB[s],zorder=3 if s!="ref" else 2)
        if s!="ref": b.plot(x,100*(v-R)/pl,color=C[s],ls=LS[s],lw=1.3)
    a.set_ylim(-0.05,1.12); b.set_ylim(-40,10); b.axhline(0,color="k",lw=0.4)
    a.set_title(f"{c}: $w$ = {w:g} cm, $g$ = {g:g} cm",fontsize=9.5,pad=2)
    a.set_xlim(-4.6,4.6); plt.setp(a.get_xticklabels(),visible=False)
    if col==0: a.set_ylabel(r"$\Delta V_w/\Delta V_w^{\rm ref}(0)$"); b.set_ylabel("diff. (%)")
    if r==1: b.set_xlabel("$x$ (cm)")
    b.set_yticks([-40,-20,0])
h,l=fig.axes[0].get_legend_handles_labels(); fig.legend(h,l,loc="lower center",ncol=5,frameon=False,bbox_to_anchor=(0.52,-0.02),fontsize=7.6,handlelength=2.2,columnspacing=1.0)
fig.subplots_adjust(left=0.075,right=0.99,top=0.95,bottom=0.15)
fig.savefig(_REPO + "/figures/out/t_wcmp.pdf")
