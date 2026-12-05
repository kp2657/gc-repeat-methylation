# 270 Fig 2 F, G: per-ancestry length slope (person-clustered SE) for example loci 6957 and 5467, from ancslope4 (relatedness-filtered, >=100 persons per ancestry shown)
import sys,os,glob;sys.path.insert(0,os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"));import fontguard
import numpy as np,pandas as pd,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
D=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");C=D+"outputs/cpg_all/";F=D+"outputs/figs/"
AN=["AFR","AMR","EAS","EUR","SAS"];S=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(C+"ancslope4_s*_INTERNAL.csv"))]).set_index("idx")
def panel(j,title,col,fn):
    r=S.loc[j];ks=[k for k in range(5) if np.isfinite(r.get("beta_%d"%k,np.nan)) and r.get("np_%d"%k,0)>=100]
    fig,ax=plt.subplots(figsize=(3.7,3.0));y=np.arange(len(ks))[::-1]
    b=np.array([r["beta_%d"%k] for k in ks]);se=np.array([r["se_%d"%k] for k in ks])
    ax.errorbar(b,y,xerr=1.96*se,fmt="o",ms=4,color=col,ecolor=col,lw=1,capsize=2);ax.axvline(0,color="#888888",lw=0.6,ls="--")
    ax.set_yticks(y);ax.set_yticklabels([AN[k] for k in ks],fontsize=7);ax.set_xlabel("Slope of methylation on repeat length (95% CI)",fontsize=7)
    ax.set_title(title,fontsize=7,loc="left",color=col,fontweight="bold",pad=2);ax.tick_params(labelsize=7,length=2)
    for s in("top","right"):ax.spines[s].set_visible(False)
    lim=max(abs(b-1.96*se).max(),abs(b+1.96*se).max())*1.15;ax.set_xlim(-lim if b.max()<0 else min(-0.05*lim,(b-1.96*se).min()*1.1),0.05*lim if b.max()<0 else lim) if False else None
    fig.tight_layout(pad=0.4);fig.savefig(F+fn,dpi=300);plt.close(fig);print(j,[(AN[k],round(float(S.loc[j]["beta_%d"%k]),2)) for k in ks])
panel(6957,"Example 1 by ancestry (locus 6957)","#0072B2","fig2v6_F.png");panel(5467,"Example 2 by ancestry (locus 5467)","#E69F00","fig2v6_G.png")
