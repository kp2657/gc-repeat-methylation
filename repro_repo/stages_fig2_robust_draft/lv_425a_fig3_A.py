"""425: Fig 3 panel A (boxed flowchart, Fig 2A style) for the gain-only 67-call set. Writes outputs/figs/fig3lv_A.png"""
import sys,os;sys.path.insert(0,os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"));import fontguard
import pandas as pd
import matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
P=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");CA=P+"outputs/cpg_all/";F=P+"outputs/figs/"
a=pd.read_csv("/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pilot/new_methyl/fig3/fs417_repooled_lockedoutlier_INTERNAL.csv");a["q_bh"]=a.q_pooled;fin=pd.read_csv("/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pilot/new_methyl/fig3/fig3_final_set_lockedoutlier_INTERNAL.csv")
steps=[(2649,"autosomal outlier\nloci scanned","fff"),(len(a),"tested","fff"),(int((a.q_bh<0.05).sum()),"BH q < 0.05","fff"),(len(fin),"independent","fin")]
txt=["rare-long vs common length groups;\nbest CpG window; permutation test\n(within-ancestry shuffles)","gain in the window, BH FDR 5%","SuSiE: repeat PIP > 0.95\n(no near-collinear SNP)"]
fig,ax=plt.subplots(figsize=(2.0,3.4));ax.set_xlim(0,1);ax.set_ylim(-0.02,1.04);ax.axis("off")
ys=[0.86,0.58,0.30,0.02];bw,bh=0.50,0.15
for i,(n,l,k) in enumerate(steps):
    fc="#fbe3b0" if k=="fin" else "#e6e6e6";ec="#d9a441" if k=="fin" else "#8c8c8c"
    ax.add_patch(FancyBboxPatch((0.08,ys[i]),bw,bh,boxstyle="round,pad=0.01,rounding_size=0.015",fc=fc,ec=ec,lw=0.6))
    ax.text(0.08+bw/2,ys[i]+bh*0.72,format(n,","),ha="center",va="center",fontsize=7,fontweight="bold")
    ax.text(0.08+bw/2,ys[i]+bh*0.30,l,ha="center",va="center",fontsize=5.5)
    if i<3:
        ax.annotate("",xy=(0.08+bw/2,ys[i+1]+bh+0.005),xytext=(0.08+bw/2,ys[i]-0.005),arrowprops=dict(arrowstyle="->",lw=0.5,color="#555"))
        ax.text(0.08+bw/2+0.03,(ys[i]+ys[i+1]+bh)/2,txt[i],fontsize=4.8,va="center",ha="left",color="#333")
fig.savefig(F+"fig3lv_A.png",dpi=300,bbox_inches="tight",pad_inches=0.03);print("saved",[s[0] for s in steps])
