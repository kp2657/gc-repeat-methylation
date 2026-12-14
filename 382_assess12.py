
import numpy as np,pandas as pd
import matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator,NullFormatter
P="/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/"
L=[(709,"gain","FAILS: strong effect, 0 standouts"),(10224,"loss","FAILS: strong effect, 0 standouts"),(3662,"gain","FAILS: graded?"),(9619,"gain","FAILS: graded?"),
   (9947,"loss","FAILS: graded?"),(11257,"loss","FAILS: graded?"),(1410,"gain","FAILS: control, 0 of 104"),(10318,"gain","CALL: LINGO3, 5 of 71"),
   (11636,"loss","CALL: 15 of 64"),(1174,"loss","CALL: 23 of 70"),(2804,"gain","CALL: 4 of 15"),(11701,"loss","CALL: 18 of 41")]
def bhmask(p,q=0.05):
    m=len(p);o=np.argsort(p);ok=p[o]<=q*np.arange(1,m+1)/m;msk=np.zeros(m,bool)
    if ok.any(): msk[o[:np.max(np.where(ok)[0])+1]]=True
    return msk
plt.rcParams.update({"font.size":8,"axes.titlesize":8,"axes.labelsize":8,"xtick.labelsize":7,"ytick.labelsize":7,"axes.spines.top":False,"axes.spines.right":False})
fig,axs=plt.subplots(3,4,figsize=(12,8.6))
for ax,(j,d,t) in zip(axs.ravel(),L):
    z=np.load("/home/jupyter/gal2/%d_%s.npz"%(j,d));hm=z["hm"];hl=z["hl"];top=z["top"]
    ok=np.isfinite(hm)&np.isfinite(hl)&(hl>0);hm=hm[ok];hl=hl[ok];top=top[ok]
    p90=np.percentile(hl[~top],90);cm=(~top)&(hl<=p90);ref=np.sort(hm[cm]);n=len(ref);gain=d=="gain"
    gv=hm[top];c=(n-np.searchsorted(ref,gv,side="left")) if gain else np.searchsorted(ref,gv,side="right")
    st=bhmask((1.0+c)/(n+1.0));col="#009E73" if gain else "#CC79A7"
    ax.scatter(hl[cm],hm[cm],s=3,c="#999999",alpha=.25,lw=0,rasterized=True)
    ax.scatter(hl[(~top)&~cm],hm[(~top)&~cm],s=5,c="#4d4d4d",alpha=.55,lw=0)
    gl=hl[top];ax.scatter(gl[~st],gv[~st],s=10,c=col,alpha=.4,lw=0);ax.scatter(gl[st],gv[st],s=16,c=col,alpha=1,lw=.4,edgecolors="k")
    ax.set_xscale("log");ax.xaxis.set_major_locator(LogLocator(base=10,numticks=6));ax.xaxis.set_minor_formatter(NullFormatter());ax.set_ylim(-0.03,1.03)
    ax.set_title("%d %s  (%d standouts of %d)\n%s"%(j,d,st.sum(),len(gv),t),pad=3)
    ax.set_xlabel("haplotype length (bp)");ax.set_ylabel("region methylation")
fig.text(0.5,0.005,"grey: common alleles (<= locus p90 length); dark grey: other non-group alleles; colour: called group (outlined = stands out vs common alleles, BH 5% within group)",ha="center",fontsize=7)
fig.tight_layout(rect=(0,0.02,1,1));out=P+"outputs/figs/fig3_assess_12loci_2026-12-12.png";fig.savefig(out,dpi=150);print("saved")
