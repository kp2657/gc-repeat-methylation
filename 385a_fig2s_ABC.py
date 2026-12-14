
import sys,os
sys.path.insert(0,os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"))
import fontguard
import numpy as np,pandas as pd
import matplotlib;matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
H=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
C=H+"outputs/cpg_all/";F=H+"outputs/figs/"
# counts: verified from tables where possible; others recorded 2026-12-04 (see PROJECT-INDEX)
fin=pd.read_csv(C+"fig2_final_set_susie_INTERNAL.csv");N_FINAL=len(fin)
_S=pd.read_csv(C+"fig2_susie_final_INTERNAL.csv");N_RUN=int(_S.replicated.sum());N_PASS=int((_S.susie_pass&_S.replicated).sum())
N_REP=int(pd.read_csv(C+"fig2_rep4_INTERNAL.csv").rep.sum())
CN=pd.read_csv(C+"fig2_funnel_counts_INTERNAL.csv").set_index("step").n  # from 263a (no typed counts)
FUN=[(int(CN.variable),"variable repeats","at least 4 distinct allele lengths in cohort"),
(int(CN.detected),"detected","length effect, permutation P<0.05;\nat least 4 lengths in the region"),
(int(CN.substantial),"substantial","eta-squared at least 0.10, permutation P<0.05"),
(730,"testable","182 untestable\n(<2 ancestries, 100+ alleles)"),
(N_REP,"replicated","same direction in all tested;\nmeta-analysis q<0.05"),
(N_PASS,"SuSiE pass",str(N_RUN)+" run; repeat PIP > 0.95"),
(N_FINAL,"independent","|r| <= 0.9 with lead SNP;\nno SNP conditioning")]
bw,bh,gap=26,8.6,5.8;top=97;n=len(FUN)
fig,ax=plt.subplots(figsize=(2.7,4.9));ax.set_xlim(-1,92);ax.set_ylim(0,100);ax.axis("off")
for i,(cnt,lab,rule) in enumerate(FUN):
    y0=top-(i+1)*bh-i*gap;last=i==n-1
    ax.add_patch(FancyBboxPatch((0,y0),bw,bh,boxstyle="round,pad=0,rounding_size=1.5",fc="#CCE3F0" if last else "#F2F2F2",ec="#0072B2" if last else "#8C8C8C",lw=0.7))
    ax.text(bw/2,y0+bh*0.68,format(cnt,","),ha="center",va="center",fontsize=8,fontweight="bold")
    ax.text(bw/2,y0+bh*0.28,lab,ha="center",va="center",fontsize=7,linespacing=1.1)
    if i<n-1:
        ax.annotate("",xy=(bw/2,y0-gap+0.4),xytext=(bw/2,y0-0.4),arrowprops=dict(arrowstyle="-|>",color="#555555",lw=0.8,shrinkA=0,shrinkB=0))
        ax.text(bw/2+3,y0-gap/2,FUN[i+1][2],ha="left",va="center",fontsize=7,color="#444444",linespacing=1.2)
fig.savefig(F+"fig2s_A.png",dpi=300);plt.close(fig)
# examples B,C
def level_panel(j,title,fn,col):
    d=pd.read_csv(H+"outputs/run_2026-12-01/lvl_unc/%d.csv"%j,index_col=0);d=d[d.n>3].sort_index()
    p=(d.m/d.c).values
    fig,ax=plt.subplots(figsize=(3.9,2.05))
    ax.scatter(d.index,p,s=14,color=col,lw=0,zorder=3)
    ax.set_ylim(-0.03,1.03);ax.set_xlabel("Repeat units",fontsize=7);ax.set_ylabel("Region methylation",fontsize=7)
    ax.set_title(title,fontsize=7,loc="left",color=col,fontweight="bold",pad=2)
    ax.tick_params(labelsize=7,length=2);[ax.spines[s].set_visible(False) for s in ("top","right")]
    fig.tight_layout(pad=0.4);fig.savefig(F+fn,dpi=300);plt.close(fig)
    return d
d1=level_panel(6957,"Example 1 (locus 6957)","fig2v6_B.png","#0072B2")
d2=level_panel(5467,"Example 2 (locus 5467)","fig2v6_C.png","#E69F00")
print("A final",N_FINAL,"levels",len(d1),len(d2))
