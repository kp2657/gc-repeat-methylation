# 269b Fig 2 H-K row: genomic features of the 230 vs the other assessable loci (from 269a table). No counts shown (small cells).
import sys,os;sys.path.insert(0,os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"));import fontguard
import numpy as np,pandas as pd,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
D=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");R=pd.read_csv(D+"outputs/cpg_all/fig2_HK_features_INTERNAL.csv").set_index("feature")
plt.rcParams.update({"font.size":8,"axes.linewidth":0.5,"pdf.fonttype":42})
CG,CO="#0072B2","#B3B3B3"
REG=["Promoter","5\u2032 UTR","Exon","Intron","3\u2032 UTR","Intergenic"];ISL=["CpG island","Prom. + island"]
fig,ax=plt.subplots(1,4,figsize=(7.6,2.35),gridspec_kw=dict(width_ratios=[1.15,0.85,1.15,0.85],wspace=0.95))
def bars(a,fe,title):
    y=np.arange(len(fe))[::-1];a.barh(y+0.19,R.loc[fe,"pct_group"],0.36,color=CG,lw=0);a.barh(y-0.19,R.loc[fe,"pct_other"],0.36,color=CO,lw=0)
    a.set_yticks(y);a.set_yticklabels(fe,fontsize=8);a.set_xlabel("% of loci",fontsize=8);a.set_title(title,fontsize=8,loc="left");a.tick_params(length=2,width=0.5,labelsize=8)
    for s in("top","right"):a.spines[s].set_visible(False)
def forest(a,fe):
    y=np.arange(len(fe))[::-1];o=R.loc[fe]
    a.errorbar(o.OR,y,xerr=[o.OR-o.lo,o.hi-o.OR],fmt="o",ms=3,color="black",lw=0.7,capsize=1.5);a.axvline(1,color="#888888",lw=0.5,ls="--");a.set_xscale("log");a.set_xlim(0.1,10)
    a.set_yticks(y);a.set_yticklabels(["%s%s"%(f," *" if o.loc[f,"q"]<0.05 else "") for f in fe],fontsize=8);a.set_xlabel("odds ratio (230 vs other assessable)",fontsize=7);a.tick_params(length=2,width=0.5,labelsize=8)
    for s in("top","right"):a.spines[s].set_visible(False)
bars(ax[0],REG,"Gene region");bars(ax[1],ISL,"CpG island");forest(ax[2],REG);forest(ax[3],ISL)
ax[0].legend(handles=[plt.Rectangle((0,0),1,1,color=CG),plt.Rectangle((0,0),1,1,color=CO)],labels=["230 length-dependent","other assessable"],fontsize=7,frameon=False,loc="lower right",bbox_to_anchor=(1.0,-0.62),ncol=2)
fig.text(0.62,0.01,"* BH q < 0.05 (Fisher exact, 8 features)",fontsize=7)
fig.savefig(D+"outputs/figs/fig2v6_HK.png",dpi=300,bbox_inches="tight",pad_inches=0.05);print("saved",os.path.getsize(D+"outputs/figs/fig2v6_HK.png"))
