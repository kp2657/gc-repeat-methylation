import sys,os;sys.path.insert(0,os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"));import fontguard
import matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
D=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(D);sys.path.insert(0,D)
from config import OUT
HIT="#D55E00"
steps=[("Loci scanned","12,023"),("At least one methylation-outlier call","9,588"),("After per-call reference filter","8,198"),("After mode filter","8,046"),("Testable for length enrichment","6,353"),("Length-dependent calls (BH q<0.05)","188"),("Repeat-supported (SuSiE repeat PIP>0.95)","116")]
rules=["run of >=5 CpGs shifted >=0.3 from the locus median","call must differ from >=95% of reference haplotypes","call sits in a state held by <=5% of alleles",">=3 persons with a call, >=50 usable alleles, tail level met","BH q<0.05, ancestry-stratified permutation","fine-mapped with common SNPs within 250 kb"]
fig,a=plt.subplots(figsize=(2.9,5.4));a.set_xlim(0,10);a.set_ylim(-5,30);a.axis("off")
bh,gap=2.6,2.4;y=29.5
for i,(t,n) in enumerate(steps):
    last=i==len(steps)-1
    a.add_patch(Rectangle((0.3,y-bh),9.4,bh,fc="white",ec=HIT if last else "k",lw=0.8 if last else 0.5))
    a.text(5,y-bh/2,t+chr(10)+n,ha="center",va="center",fontsize=7,color=HIT if last else "k")
    if not last:
        a.annotate("",xy=(5,y-bh-gap+0.1),xytext=(5,y-bh),arrowprops=dict(arrowstyle="-|>",lw=0.5,color="k"))
        a.text(5.5,y-bh-gap/2,rules[i],ha="left",va="center",fontsize=7)
    y-=bh+gap
fig.savefig(OUT+"figs/fig3v13_A.png",dpi=300,bbox_inches="tight");print("A saved")
