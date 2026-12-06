# 269b Fig 2 H-K row: genomic features of the 230 vs the other assessable loci (from 269a table). No counts shown (small cells).
import sys,os;sys.path.insert(0,os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"));import fontguard
import numpy as np,pandas as pd,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
D=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");R=pd.concat([pd.read_csv(D+"outputs/cpg_all/fig2_HK_features_INTERNAL.csv"),pd.read_csv(D+"outputs/cpg_all/fig2_HK_motif_INTERNAL.csv")]).set_index("feature")
plt.rcParams.update({"font.size":8,"axes.linewidth":0.5,"pdf.fonttype":42})
CG,CO="#0072B2","#B3B3B3"
REG=["Promoter","5\u2032 UTR","Exon","Intron","3\u2032 UTR","Intergenic"];ISL=["CpG island","Prom. + island"]
fig,ax=plt.subplots(1,4,figsize=(7.6,2.6),gridspec_kw=dict(width_ratios=[1.15,0.85,1.15,0.85],wspace=0.95))
def bars(a,fe,title):
    y=np.arange(len(fe))[::-1];a.barh(y+0.19,R.loc[fe,"pct_group"],0.36,color=CG,lw=0);a.barh(y-0.19,R.loc[fe,"pct_other"],0.36,color=CO,lw=0)
    a.set_yticks(y);a.set_yticklabels(fe,fontsize=8);a.set_xlabel("% of loci",fontsize=8);a.set_title(title,fontsize=8,loc="left");a.tick_params(length=2,width=0.5,labelsize=8)
    for s in("top","right"):a.spines[s].set_visible(False)
def forest(a,fe):
    y=np.arange(len(fe))[::-1];o=R.loc[fe]
    a.errorbar(o.OR,y,xerr=[o.OR-o.lo,o.hi-o.OR],fmt="o",ms=3,color="black",lw=0.7,capsize=1.5);a.axvline(1,color="#888888",lw=0.5,ls="--");a.set_xscale("log");a.set_xlim(0.1,10)
    a.set_yticks(y);a.set_yticklabels(["%s%s"%(f," *" if o.loc[f,"q"]<0.05 else "") for f in fe],fontsize=8);a.set_xlabel("odds ratio (230 vs other assessable)",fontsize=7);a.tick_params(length=2,width=0.5,labelsize=8)
    for s in("top","right"):a.spines[s].set_visible(False)
EL=REG+ISL;MO=[m for m in pd.read_csv(D+"outputs/cpg_all/fig2_HK_motif_INTERNAL.csv").feature]
bars(ax[0],EL,"Genomic element");forest(ax[1],EL);bars(ax[2],MO,"Repeat motif (>=1% of assessable loci)");forest(ax[3],MO)
for a,t in zip(ax,"HIJK"):a.text(-0.05 if t in "HJ" else -0.05,1.12,t,transform=a.transAxes,fontsize=10,fontweight="bold",va="bottom",ha="right")
from matplotlib.patches import Patch
fig.legend(handles=[Patch(color=CG,label="230 SuSiE-supported"),Patch(color=CO,label="Other assessable loci")],loc="lower center",ncol=2,frameon=False,fontsize=8,bbox_to_anchor=(0.5,-0.02))
fig.subplots_adjust(left=0.1,right=0.99,top=0.88,bottom=0.28)
fig.savefig(D+"outputs/figs/fig2v6_HK.png",dpi=300);print("saved")
