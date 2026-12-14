
import os,glob,numpy as np,pandas as pd
import matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
P="/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/"
sel=pd.read_csv(P+"outputs/cpg_all/fig3_gallery_sel_INTERNAL.csv")
plt.rcParams.update({"font.size":6,"axes.titlesize":6,"axes.labelsize":6,"xtick.labelsize":5,"ytick.labelsize":5,"axes.spines.top":False,"axes.spines.right":False})
grps=["weak (<0.1)","mid (0.1-0.25)","strong (>=0.3)","uncalled, top effect"]
fig,axs=plt.subplots(4,8,figsize=(14,7.6))
for gi,g in enumerate(grps):
    sub=sel[sel.grp==g].reset_index(drop=True)
    for ci in range(8):
        ax=axs[gi,ci]
        if ci>=len(sub): ax.axis("off");continue
        r=sub.iloc[ci];fn="/home/jupyter/gal/%d_%s.npz"%(int(r.idx),r.dir)
        if not os.path.exists(fn): ax.text(.5,.5,"missing",ha="center");continue
        z=np.load(fn);hm=z["hm"];al=z["alen"];t=z["istop"]&z["islong"];ok=np.isfinite(hm)&np.isfinite(al)&(al>0)
        col="#009E73" if r.dir=="gain" else "#CC79A7"
        ax.scatter(al[ok&~t],hm[ok&~t],s=2,c="#999999",alpha=.25,lw=0,rasterized=True)
        ax.scatter(al[ok&t],hm[ok&t],s=6,c=col,alpha=.9,lw=0)
        ax.set_xscale("log");ax.set_ylim(-0.03,1.03)
        ax.set_title("%d %s  d=%.2f k=%d"%(int(r.idx),r.dir,r.delta,int(r.k)),pad=2)
        if ci==0: ax.set_ylabel(g+"\nregion methylation")
        if gi==3: ax.set_xlabel("allele length (bp)")
fig.tight_layout()
out=P+"outputs/figs/fig3_gallery_2026-12-12.png"
fig.savefig(out,dpi=170);print("saved",out)
