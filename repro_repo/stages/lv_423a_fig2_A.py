
import sys,os
sys.path.insert(0,os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"))
import fontguard
import pandas as pd
import matplotlib;matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
H=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
C=H+"outputs/cpg_all/";F=H+"outputs/figs/"
CN=pd.read_csv(C+"fig2_funnel_counts_lockedvar_INTERNAL.csv")
print(CN.to_string())
FUN=[(9114,"variable repeats","autosomal; SD or Tukey-outlier spread,\nat least 4 lengths with 3 or more alleles each"),
(4408,"detected","length effect, permutation P < 0.05;\nat least 4 length levels"),
(918,"substantial","eta-squared at least 0.10,\npermutation P < 0.05"),
(912,"testable","6 not testable for replication\n(fewer than 3 ancestries with data)"),
(848,"replicated","same direction in all tested;\nmeta-analysis q < 0.05"),
(613,"SuSiE pass","848 run; repeat PIP > 0.95"),
(564,"independent","|r| <= 0.9 with lead SNP;\nno SNP conditioning")]
bw,bh,gap=30,6.4,9.8;top=105;n=len(FUN)
fig,ax=plt.subplots(figsize=(3.4,3.9));ax.set_xlim(-1,100);ax.set_ylim(-2,108);ax.axis("off")
for i,(cnt,lab,rule) in enumerate(FUN):
    y0=top-(i+1)*bh-i*gap;last=i==n-1
    ax.add_patch(FancyBboxPatch((0,y0),bw,bh,boxstyle="round,pad=0,rounding_size=1.5",fc="#CCE3F0" if last else "#F2F2F2",ec="#0072B2" if last else "#8C8C8C",lw=0.7))
    ax.text(bw/2,y0+bh*0.66,format(cnt,","),ha="center",va="center",fontsize=7,fontweight="bold")
    ax.text(bw/2,y0+bh*0.27,lab,ha="center",va="center",fontsize=6)
    if i==0: ax.text(bw+3,y0+bh/2,rule,ha="left",va="center",fontsize=5.5,color="#333333")
    if i>0:
        ax.annotate("",xy=(bw/2,y0+bh+0.3),xytext=(bw/2,y0+bh+gap-0.3),arrowprops=dict(arrowstyle="->",lw=0.6,color="#555555"))
        ax.text(bw+3,y0+bh+gap/2,rule,ha="left",va="center",fontsize=5.5,color="#333333")
fig.savefig(F+"fig2lv_A.png",dpi=300,bbox_inches="tight",pad_inches=0.05);print("saved")
