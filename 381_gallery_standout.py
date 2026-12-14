
import numpy as np,pandas as pd
import matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
P="/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/";C=P+"outputs/cpg_all/"
sel=pd.read_csv(C+"fig3_gallery_sel_INTERNAL.csv");R=pd.read_csv(C+"proto_standout_INTERNAL.csv")
sel=sel[sel.grp!="uncalled, top effect"]
ctl=R[R.idx.isin([1409,6922,6547,10318,1410])&(R.dir=="gain")][["idx","dir"]].assign(grp="controls")
sel=pd.concat([sel[["idx","dir","grp"]],ctl],ignore_index=True)
def bhmask(p,q=0.05):
    m=len(p);o=np.argsort(p);ok=p[o]<=q*np.arange(1,m+1)/m
    msk=np.zeros(m,bool)
    if ok.any(): msk[o[:np.max(np.where(ok)[0])+1]]=True
    return msk
plt.rcParams.update({"font.size":6,"axes.titlesize":6,"axes.labelsize":6,"xtick.labelsize":5,"ytick.labelsize":5,"axes.spines.top":False,"axes.spines.right":False})
grps=["weak (<0.1)","mid (0.1-0.25)","strong (>=0.3)","controls"]
fig,axs=plt.subplots(4,8,figsize=(14,7.6))
for gi,g in enumerate(grps):
    sub=sel[sel.grp==g].reset_index(drop=True)
    for ci in range(8):
        ax=axs[gi,ci]
        if ci>=len(sub): ax.axis("off");continue
        r=sub.iloc[ci];z=np.load("/home/jupyter/gal2/%d_%s.npz"%(int(r.idx),r.dir));hm=z["hm"];hl=z["hl"];top=z["top"]
        ok=np.isfinite(hm)&np.isfinite(hl)&(hl>0);hm=hm[ok];hl=hl[ok];top=top[ok]
        p90=np.percentile(hl[~top],90);cm=(~top)&(hl<=p90);ref=np.sort(hm[cm]);n=len(ref);gain=r.dir=="gain"
        gv=hm[top];c=(n-np.searchsorted(ref,gv,side="left")) if gain else np.searchsorted(ref,gv,side="right")
        st=bhmask((1.0+c)/(n+1.0));col="#009E73" if gain else "#CC79A7"
        ax.scatter(hl[cm],hm[cm],s=2,c="#999999",alpha=.25,lw=0,rasterized=True)
        ax.scatter(hl[(~top)&~cm],hm[(~top)&~cm],s=3,c="#5b5b5b",alpha=.5,lw=0)
        gl=hl[top];ax.scatter(gl[~st],gv[~st],s=6,c=col,alpha=.35,lw=0)
        ax.scatter(gl[st],gv[st],s=9,c=col,alpha=1,lw=.3,edgecolors="k")
        ax.set_xscale("log");ax.set_ylim(-0.03,1.03)
        ax.set_title("%d %s  standouts %d/%d%s"%(int(r.idx),r.dir,st.sum(),len(gv),"  CALL" if st.sum()>=3 else "  no"),pad=2)
        if ci==0: ax.set_ylabel(g+"\nregion methylation")
        if gi==3: ax.set_xlabel("haplotype length (bp)")
fig.tight_layout();out=P+"outputs/figs/fig3_gallery_standout_2026-12-12.png";fig.savefig(out,dpi=170);print("saved")
