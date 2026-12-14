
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
fin=pd.read_csv(C+"fig2_final_set_v564_INTERNAL.csv");N_FINAL=len(fin)
_S=pd.read_csv(C+"fig2_susie_final_relaxed2_rebuilt_INTERNAL.csv");N_RUN=int(_S.replicated.sum());N_PASS=int((_S.susie_pass&_S.replicated).sum())
N_REP=int(pd.read_csv(C+"fig2_rep4_v564_INTERNAL.csv").rep.sum())
CN=pd.read_csv(C+"fig2_funnel_counts_relaxed_INTERNAL.csv").set_index("step").n  # from 263a (no typed counts)
FUN=[(int(CN["variable"]),"variable repeats","autosomal; at least 4 distinct\nallele lengths in cohort"),
(int(CN["detected"]),"detected","length effect, permutation P<0.05;\nat least 4 lengths with 3 or\nmore alleles each"),
(int(CN["substantial"]),"substantial","eta-squared at least 0.10, permutation P<0.05"),
(int(CN["testable"]),"testable",str(int(CN["substantial"]-CN["testable"]))+" untestable\n(<3 ancestries with data)"),
(int(CN["replicated"]),"replicated","same direction in all tested;\nmeta-analysis q<0.05"),
(int(CN["susie_pass"]),"SuSiE pass",str(int(CN["replicated"]))+" run; repeat PIP > 0.95"),
(N_FINAL,"independent","|r| <= 0.9 with lead SNP;\nno SNP conditioning")]
bw,bh,gap=26,8.6,5.8;top=105;n=len(FUN)
fig,ax=plt.subplots(figsize=(2.7,4.9));ax.set_xlim(-1,92);ax.set_ylim(0,108);ax.axis("off")
for i,(cnt,lab,rule) in enumerate(FUN):
    y0=top-(i+1)*bh-i*gap;last=i==n-1
    ax.add_patch(FancyBboxPatch((0,y0),bw,bh,boxstyle="round,pad=0,rounding_size=1.5",fc="#CCE3F0" if last else "#F2F2F2",ec="#0072B2" if last else "#8C8C8C",lw=0.7))
    ax.text(bw/2,y0+bh*0.68,format(cnt,","),ha="center",va="center",fontsize=8,fontweight="bold")
    ax.text(bw/2,y0+bh*0.28,lab,ha="center",va="center",fontsize=7,linespacing=1.1)
    if i<n-1:
        ax.annotate("",xy=(bw/2,y0-gap+0.4),xytext=(bw/2,y0-0.4),arrowprops=dict(arrowstyle="-|>",color="#555555",lw=0.8,shrinkA=0,shrinkB=0))
        ax.text(bw/2+3,y0-gap/2,FUN[i+1][2],ha="left",va="center",fontsize=7,color="#444444",linespacing=1.2)
fig.savefig(F+"fig2v564_A.png",dpi=300);plt.close(fig)
