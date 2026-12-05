# 271b Fig 2 F,G: per-length methylation points split by ancestry (same style as B,C); tables from 271a (lvl_anc)
import os,numpy as np,pandas as pd,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
H=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");F=H+"outputs/figs/"
ANC=[("AFR","#E69F00"),("AMR","#CC79A7"),("EAS","#009E73"),("EUR","#0072B2"),("SAS","#999999")]
def panel(j,title,fn):
    fig,ax=plt.subplots(figsize=(3.46,3.0));n=0
    for g,(nm,c) in enumerate(ANC):
        p=H+"outputs/run_2026-12-01/lvl_anc/%d_%d.csv"%(j,g)
        if not os.path.exists(p):continue
        d=pd.read_csv(p,index_col=0);d=d[d.n>3].sort_index()
        if len(d)==0:continue
        ax.scatter(d.index,(d.m/d.c).values,s=11,color=c,lw=0,alpha=.9,label=nm,zorder=3);n+=len(d)
    ax.set_ylim(-0.03,1.03);ax.set_xlabel("Repeat units",fontsize=7);ax.set_ylabel("Region methylation",fontsize=7)
    ax.set_title(title,fontsize=7,loc="left",fontweight="bold",pad=16)
    ax.legend(fontsize=5.5,frameon=False,ncol=5,loc="lower center",bbox_to_anchor=(0.5,1.0),handletextpad=0.1,columnspacing=0.6,borderpad=0)
    ax.tick_params(labelsize=7,length=2);[ax.spines[s].set_visible(False) for s in ("top","right")]
    fig.tight_layout(pad=0.4);fig.savefig(F+fn,dpi=300);plt.close(fig);return n
print(panel(6957,"Locus 6957 by ancestry","fig2v6_F.png"),panel(5467,"Locus 5467 by ancestry","fig2v6_G.png"))
