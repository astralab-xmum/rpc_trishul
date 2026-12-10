import os as _os
# repository root (folder with CITATION.cff) and data folder ($RPC_DATA, default <repo>/data)
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_REPO = _HERE
while not _os.path.isfile(_os.path.join(_REPO, "CITATION.cff")) and _os.path.dirname(_REPO) != _REPO:
    _REPO = _os.path.dirname(_REPO)
DATA = _os.environ.get("RPC_DATA", _os.path.join(_REPO, "data"))
_os.chdir(_HERE)
_os.makedirs(_REPO + "/figures/out", exist_ok=True)
import sys, json, numpy as np
sys.path.insert(0,_REPO + "/analysis/common"); import pubstyle as ps
ps.OUT=_REPO + "/figures/out/"
from pubstyle import *
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
sys.path.insert(0,_REPO + "/analysis/signals"); from load import *
SC_={"elmer":dict(color=BLACK,ls="-"),"nebem2":dict(color=BLUE,ls="--"),"paraplate":dict(color=VERM,ls=":")}
LBL={"elmer":"Elmer","nebem2":"neBEM","paraplate":"ParaPlate"}
def sv(fig,name):
    fig.savefig(ps.OUT+name+".pdf"); fig.savefig(ps.OUT+name+".png",dpi=200); plt.close(fig)
which=sys.argv[1:] or ["layout","drift","avg","mapsig","aval","time","pos"]

if "layout" in which:
    PMK={"centre":"o","strip_edge":"s","gap_centre":"D","near_boundary":"^","strip_end":"v","spacer_edge":"<","spacer_near":">"}
    PL={"centre":"centre","strip_edge":"strip edge","gap_centre":"gap centre","near_boundary":"near boundary","strip_end":"strip end","spacer_edge":"spacer edge","spacer_near":"near spacer"}
    fig,axs=plt.subplots(1,6,figsize=(DC,1.75),sharey=True)
    for ax,c in zip(axs,ORDER):
        n,w,g=LAY[c]; p=w+g
        ax.add_patch(Rectangle((-5,-5),10,10,fc="#D9D9D9",ec="none")); ax.add_patch(Rectangle((-4.5,-4.5),9,9,fc="white",ec="none"))
        for k in range(n):
            xc=(k-(n-1)/2)*p; ax.add_patch(Rectangle((xc-w/2,-4.5),w,9,fc="#F6D9C4",ec="#B87333",lw=0.4))
        ax.add_patch(Rectangle((-0.55,-0.55),1.1,1.1,fc="#8C8C8C",ec="none"))
        ax.plot([0,p/2],[2.25,2.25],color=GREEN,lw=2.2,solid_capstyle="butt",zorder=4)
        pos={"centre":(0,2.25),"strip_edge":(w/2,2.25),"gap_centre":(w/2+g/2,2.25),"near_boundary":(4.15,2.25),"strip_end":(0,4.15),"spacer_edge":(0,0.65),"spacer_near":(0,0.85)}
        for q,(x,z) in pos.items(): ax.plot(x,z,PMK[q],ms=3.0,mfc="k",mec="white",mew=0.4,zorder=5)
        ax.set_xlim(-5,5); ax.set_ylim(-5,5); ax.set_aspect("equal"); ax.set_xticks([-4,0,4]); ax.set_yticks([-4,0,4])
        ax.set_title(f"{c}\n{n} × {w:g} cm, $g$ = {g:g} cm",fontsize=7,pad=3,linespacing=1.1); ax.set_xlabel("$x$ (cm)")
    axs[0].set_ylabel("$z$ (cm)")
    h=[plt.Line2D([],[],ls="none",marker=PMK[q],ms=4,mfc="k",mec="white",label=PL[q]) for q in PMK]
    h.append(plt.Line2D([],[],color=GREEN,lw=2.2,label="uniform-$x$ scan"))
    fig.legend(handles=h,loc="lower center",ncol=8,bbox_to_anchor=(0.5,-0.12),handletextpad=0.2,columnspacing=1.0)
    fig.subplots_adjust(wspace=0.08); sv(fig,"layouts")

if "drift" in which:
    sys.path.insert(0,_REPO + "/solvers/common"); from stripio import Map
    from scipy.interpolate import RegularGridInterpolator as RGI
    U=DATA + "/"; P_=U+"study/cases/"
    F={"Elmer":U+"elmer_conv/conv_elmer/hGas_0.05/Elmer_hGas0.05_drift_field_XYZ.dat","neBEM":P_+"nebem_v2/drift/aligned_nohc_cell/solve_e0.24/neBEM_drift_field_XYZ.dat",
       "ParaPlate":P_+"paraplate/case_V01/ParaPlate_drift_field_XYZ.dat"}
    ST={"Elmer":dict(color=BLACK,ls="-",lw=1.2),"neBEM":dict(color=BLUE,ls="--"),"ParaPlate":dict(color=VERM,ls=":")}
    Mp={k:Map(v) for k,v in F.items()}; iy=10
    fig,axs=plt.subplots(2,2,figsize=(DC,3.6),sharex="col",gridspec_kw=dict(height_ratios=[1.6,1],hspace=0.07,wspace=0.2))
    xs=np.linspace(-4.45,4.45,400); zs=np.linspace(0.6,4.45,300)
    ref={}
    for k,m in Mp.items():
        f=RGI((m.x,m.z),-m.Fy[:,iy,:]/1e3)
        ex=f(np.c_[xs,np.full_like(xs,2.25)]); ez=f(np.c_[np.zeros_like(zs),zs])
        if k=="Elmer": ref=(ex,ez)
        axs[0,0].plot(xs,ex,label=k,**ST[k]); axs[0,1].plot(zs,ez,**ST[k])
        if k!="Elmer": axs[1,0].plot(xs,100*(ex/ref[0]-1),**ST[k]); axs[1,1].plot(zs,100*(ez/ref[1]-1),**ST[k])
    for a in axs[0]: a.set_ylim(34.5,42.8)
    for a in axs[1]: a.axhline(0,color=GREY,lw=0.4); a.set_ylim(-4,14)
    axs[0,0].set_ylabel("$|E_y|$ at mid-gap (kV/cm)"); axs[1,0].set_ylabel("diff. to Elmer (%)")
    axs[1,0].set_xlabel("$x$ (cm), $z$ = 2.25 cm"); axs[1,1].set_xlabel("$z$ (cm), $x$ = 0 (spacer face at 0.55 cm)")
    for a in axs[:,1]: a.axvspan(0.5,0.55,color="#8C8C8C",lw=0)
    label(axs[0,0],"(a)"); label(axs[0,1],"(b)"); label(axs[1,0],"(c)"); label(axs[1,1],"(d)")
    axs[0,0].legend(loc="center",ncol=2,bbox_to_anchor=(0.5,0.42))
    sv(fig,"drift_compare")

if "avg" in which:
    A=load(); E=A["elmer"]; tg=E["tg"]; t2=tg.reshape(-1,10).mean(1)
    fig,axs=plt.subplots(3,6,figsize=(DC,4.6),sharex=True)
    for j,c in enumerate(ORDER):
        for i,p in enumerate(["centre","strip_edge","gap_centre"]):
            sel=(E["case"]==c)&(E["position"]==p); ax=axs[i,j]
            for m in M:
                I=-A[m]["wf"][sel,0,0,:].mean(0); I2=I.reshape(-1,10).mean(1)
                ax.plot(t2,I2,**SC_[m],lw=1.0,label=LBL[m])
                In=-A[m]["wf"][sel,2,0,:].mean(0).reshape(-1,10).mean(1)   # right neighbour
                ax.plot(t2,In,**{**SC_[m],"lw":0.6,"alpha":0.6})
            ax.set_xlim(5,25); ax.set_ylim(bottom=0)
            if i==0: ax.set_title(c,fontsize=8)
            if j==0: ax.set_ylabel({"centre":"centre","strip_edge":"strip edge","gap_centre":"gap centre"}[p]+"\n$\\langle -i_e\\rangle$ (fC/ns)")
            if i==2: ax.set_xlabel("$t$ (ns)")
    h,l=axs[0,0].get_legend_handles_labels(); fig.legend(h,l,loc="lower center",ncol=3,bbox_to_anchor=(0.5,-0.03))
    fig.subplots_adjust(hspace=0.08,wspace=0.32); sv(fig,"avg_currents")

if "mapsig" in which:
    exec(open(_REPO + "/analysis/signals/an_mapsig2.py").read().split("for wtype in")[0])
    data={}
    for wtype in ("dVw","Ew_weighted"):
        res={}
        for c in ORDER:
            n,w,g,h=L[c]; pth=paths(c); mp={"elmer":load(pth["Elmer prod"]),"nebem2":load(pth["neBEM aligned"]),"paraplate":load(pth["ParaPlate"])}
            def val(d,x,z):
                if wtype=="dVw": A_=(d["V"][:,-1,:]-d["V"][:,0,:]).astype(float)
                else:
                    wt=np.exp(aeff*(d["y"]-d["y"][-1])); wt/=wt.sum(); A_=np.tensordot(-d["Fy"].astype(float),wt,axes=([1],[0]))
                return float(RGI((d["x"],d["z"]),A_)((x,z)))
            for p,fn in PP.items():
                x,z=fn(w,g); ve=val(mp["elmer"],x,z)
                for m in M[1:]: res.setdefault(m,[]).append((100*(val(mp[m],x,z)/ve-1),ch[f"{c}|{p}"][m]["dqh_med"]))
        data[wtype]=res
    json.dump(data,open(_REPO + "/analysis/signals/mapsig_both.json","w"))
    fig,axs=plt.subplots(1,2,figsize=(DC*0.72,2.6))
    for ax,wt,ttl in zip(axs,("dVw","Ew_weighted"),(r"$\delta\Delta V_w$ (map, %)",r"$\delta\langle E_{w,y}\rangle_\alpha$ (map, %)")):
        for m,mk in (("paraplate","^"),("nebem2","s")):
            a=np.array(data[wt][m]); ax.plot(a[:,0],a[:,1],mk,color=SC_[m]["color"],ms=3.2,mfc="none",label=LBL[m])
        ax.plot([-85,15],[-85,15],color=GREY,lw=0.6,ls="--"); ax.set_xlim(-85,15); ax.set_ylim(-85,15)
        ax.set_xlabel(ttl); ax.set_ylabel(r"paired $\delta Q_e$ (signal, %)")
        aa=np.vstack([np.array(data[wt][m]) for m in ("paraplate","nebem2")]); r=np.corrcoef(aa[:,0],aa[:,1])[0,1]; k=np.polyfit(aa[:,0],aa[:,1],1)[0]
        ax.text(0.04,0.95,f"slope {k:.3f}, $r$ = {r:.4f}",transform=ax.transAxes,va="top",fontsize=7)
    label(axs[0],"(a)"); label(axs[1],"(b)"); axs[1].legend(loc="lower right")
    fig.subplots_adjust(wspace=0.35); sv(fig,"map_vs_signal")

from load import load   # the "mapsig" block above redefines load(); restore the event loader

if "aval" in which:
    A=load(); E=A["elmer"]; nm=E["names"]; me=E["meta"]
    bulk=np.isin(E["position"],["centre","strip_edge","gap_centre","uniform_x"])
    fig,axs=plt.subplots(1,3,figsize=(DC,2.3))
    G=me[bulk,nm.index("grid_final")]; b=np.logspace(1,7.2,60)
    axs[0].hist(G,bins=b,histtype="step",color=BLACK,lw=0.9,label="bulk positions")
    G2=me[~bulk&(E["position"]!="spacer_near"),nm.index("grid_final")]; axs[0].hist(G2[G2>0],bins=b,histtype="step",color=VERM,lw=0.8,label="frame, strip end, spacer edge")
    axs[0].set_xscale("log"); axs[0].set_xlabel("avalanche size $n_\\mathrm{av}$ (electrons)"); axs[0].set_ylabel("events"); axs[0].legend(loc="upper left")
    for v in (1e6,):
        axs[0].axvline(v,color=GREY,ls=":",lw=0.6)
    d=0.1-me[bulk,nm.index("ymin_primary")]
    q=-E["q"][bulk][np.arange(bulk.sum()),(me[bulk,nm.index("main_strip")]-1).astype(int),0]
    qs=-np.nansum(E["q"][bulk][:,:,0],axis=1)
    axs[1].plot(10*d,G,".",ms=1.0,color=BLUE,alpha=0.35,rasterized=True)
    dd=np.linspace(0.02,0.2,50); axs[1].plot(10*dd,np.exp(60.21*dd),color=BLACK,lw=0.8,label=r"$e^{\alpha_\mathrm{eff}d}$")
    axs[1].set_yscale("log"); axs[1].set_xlabel("distance of first primary from anode $d$ (mm)"); axs[1].set_ylabel("$n_\\mathrm{av}$"); axs[1].legend(loc="upper left")
    ratio=qs/(G*1.602177e-4)
    axs[2].hist(ratio[G>100],bins=np.linspace(0.04,0.07,61),histtype="step",color=BLACK,lw=0.9)
    axs[2].axvline(3.3728/60.2133,color=VERM,ls="--",lw=0.8,label=r"$|E_{w,y}|/\alpha_\mathrm{eff}$, V01 centre")
    axs[2].set_xlabel(r"$\sum_k Q_{e,k}/(e\,n_\mathrm{av})$"); axs[2].set_ylabel("events"); axs[2].legend(loc="upper left")
    for a,l_ in zip(axs,"abc"): label(a,f"({l_})")
    fig.subplots_adjust(wspace=0.38); sv(fig,"avalanche")
    print("median ratio",np.median(ratio[G>100]),"frac>1e6",(G>1e6).mean(),"max",G.max())

if "time" in which:
    T=json.load(open(_REPO + "/analysis/signals/timing.json")); C=json.load(open(_REPO + "/analysis/signals/charge.json"))
    fig,axs=plt.subplots(1,3,figsize=(DC,2.5))
    PS=["centre","strip_edge","gap_centre"]; xs=np.arange(len(ORDER))
    for k,(fe,mk) in enumerate((("raw","o"),("1 ns","s"),("2 ns","D"))):
        for j,p in enumerate(PS):
            y=[T[f"{fe}|{c}|{p}"]["LE10_sig"] for c in ORDER]
            axs[0].plot(xs+0.08*(k-1)+0.27*(j-1),y,mk,ms=3,color=[BLACK,BLUE,ORANGE][j],mfc="none" if fe!="raw" else [BLACK,BLUE,ORANGE][j],label=(f"{p.replace('_',' ')}" if fe=="raw" else None))
    axs[0].axhline(1.28/(60.2133*0.00920329),color=GREY,ls="--",lw=0.7); axs[0].text(5.3,1.28/(60.2133*0.00920329)+0.04,r"$1.28/(\alpha_\mathrm{eff}v_e)$",ha="right",fontsize=6.5,color=GREY)
    axs[0].set_xticks(xs); axs[0].set_xticklabels(ORDER); axs[0].set_ylabel(r"$\sigma_t$, Elmer (ns)"); axs[0].set_ylim(1.2,2.5); axs[0].legend(loc="lower left",fontsize=6.3)
    dq=np.linspace(-0.85,0.1,100)
    for m,mk in (("paraplate","^"),("nebem2","s")):
        x=[];y=[];y2=[]
        for c in ORDER:
            for p in PS:
                x.append(C[f"{c}|{p}"][m]["dqh_med"]); y.append(1000*T[f"raw|{c}|{p}"][f"{m}_LE10_dt_med"]); y2.append(1000*T[f"raw|{c}|{p}"][f"{m}_CF20_dt_med"])
        axs[1].plot(x,y,mk,ms=3.2,mfc="none",color=SC_[m]["color"],label=LBL[m]); axs[2].plot(x,y2,mk,ms=3.2,mfc="none",color=SC_[m]["color"],label=LBL[m])
    axs[1].plot(100*dq,-1000*np.log(1+dq)/(60.2133*0.00920329),color=GREY,lw=0.8,ls="--",label=r"$-\ln(1+\delta)/(\alpha_\mathrm{eff}v_e)$")
    axs[1].set_xlabel(r"paired $\delta Q_e$ (%)"); axs[1].set_ylabel(r"paired $\Delta t$, threshold 10 % (ps)"); axs[1].legend(loc="upper right",fontsize=6.3)
    axs[2].set_xlabel(r"paired $\delta Q_e$ (%)"); axs[2].set_ylabel(r"paired $\Delta t$, constant fraction 20 % (ps)"); axs[2].axhline(0,color=GREY,lw=0.4)
    for a,l_ in zip(axs,"abc"): label(a,f"({l_})")
    fig.subplots_adjust(wspace=0.4); sv(fig,"timing")

if "pos" in which:
    Cv=json.load(open(_REPO + "/analysis/signals/pos_curves.json")); R=json.load(open(_REPO + "/analysis/signals/position.json")); Et=json.load(open(_REPO + "/analysis/signals/eta.json"))
    fig=plt.figure(figsize=(DC,4.4)); gs=fig.add_gridspec(2,6,height_ratios=[1,0.95],hspace=0.45,wspace=0.35)
    for j,c in enumerate(ORDER):
        ax=fig.add_subplot(gs[0,j]); n,w,g=LAY[c]; p=w+g
        for m in M:
            x0=np.array(Cv[c][m]["x0"]); xr=np.array(Cv[c][m]["xrec"]); b=np.linspace(0,p/2,16); xc=0.5*(b[1:]+b[:-1])
            f=[np.nanmean(xr[(x0>=b[i])&(x0<b[i+1])]) for i in range(15)]
            ax.plot(xc/p,np.array(f)/p,**SC_[m],lw=1.0,label=LBL[m])
        ax.plot([0,0.5],[0,0.5],color=GREY,lw=0.4,ls="-")
        ax.axvline(w/2/p,color="#B87333",lw=0.5,ls=":")
        ax.set_xlim(0,0.5); ax.set_ylim(-0.02,0.52); ax.set_title(c,fontsize=8); ax.set_xlabel("$x_0/p$")
        if j==0: ax.set_ylabel(r"$\langle x_\mathrm{rec}\rangle/p$")
        if j==0: label(ax,"(a)")
    h,l=ax.get_legend_handles_labels()
    ax=fig.add_subplot(gs[1,0:3]); xs=np.arange(6)
    for k,m in enumerate(M):
        y=[1e4*R[f"{c}|thr0.05|noise0.0"][m]["rms_cen"] for c in ORDER]; ax.bar(xs+0.25*(k-1),y,0.25,color=SC_[m]["color"],alpha=0.85 if m!="elmer" else 0.9,label=LBL[m])
    ax.plot(xs,[1e4*(LAY[c][1]+LAY[c][2])/np.sqrt(12) for c in ORDER],"_",ms=12,color=GREY,mew=1.2,label=r"$p/\sqrt{12}$")
    ax.set_xticks(xs); ax.set_xticklabels(ORDER); ax.set_ylabel(r"rms residual, centroid ($\mu$m)"); ax.set_ylim(0,11500); ax.legend(loc="upper right",ncol=4,fontsize=6.3); label(ax,"(b)")
    ax=fig.add_subplot(gs[1,3:6])
    for k,m in enumerate(M):
        y=[Et[c][f"E_events_cal_{m}"]["rms_um_shared"] for c in ORDER]; ax.bar(xs+0.25*(k-1),y,0.25,color=SC_[m]["color"],label=f"calibrated with {LBL[m]}")
    ax.set_xticks(xs); ax.set_xticklabels(ORDER); ax.set_ylabel(r"rms residual, 2-strip events ($\mu$m)"); ax.set_ylim(0,2400); ax.legend(loc="upper left",fontsize=6.3,ncol=3); label(ax,"(c)")
    fig.legend(h,l,loc="upper center",ncol=3,bbox_to_anchor=(0.5,1.03))
    sv(fig,"position")
