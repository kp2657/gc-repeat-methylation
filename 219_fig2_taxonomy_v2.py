
import pandas as pd,numpy as np,os
import matplotlib;matplotlib.use("Agg")
import matplotlib.pyplot as plt
P=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
t=pd.read_csv(P+"outputs/run_2026-12-01/taxonomy_final218_INTERNAL.csv")
N=len(t);B=t.set_B
short=(B=="not eligible (<4 lengths)")|(B=="not assessable (region <4 lengths)")|((t.cls=="too_few_lengths")&t.eligible&t.OUT)
elig=~short
ld=t[elig&B.isin(["LD","LD+outlier"])]
g=int((ld.cls=="graded").sum());s=int((ld.cls=="step_off").sum());u=int((ld.cls=="unclassified").sum())
nD=g+s+u;nS=int(short.sum());nE=int(elig.sum());nI=nE-nD
out=t.OUT.astype(bool)
oD=int((elig&out&B.isin(["LD+outlier"])).sum());oI=int((elig&out&~B.isin(["LD+outlier"])).sum());oS=int((short&out).sum())
print(N,nS,nE,nD,nI,g,s,u,oD,oI,oS)
col={"all":"#4D4D4D","short":"#D9D9D9","elig":"#7F7F7F","dep":"#2E7D32","ind":"#999999","g":"#0072B2","s":"#E69F00","u":"#56B4E9","o":"#D55E00"}
fig,ax=plt.subplots(figsize=(7.4,4.4))
def bar(y,items):
    x=0
    for nm,c,cl in items:
        w=c/N*100
        ax.barh(y,w,left=x,color=cl,edgecolor="white",height=0.6)
        dark=cl in ("#4D4D4D","#7F7F7F","#0072B2","#2E7D32")
        if w>7: ax.text(x+w/2,y,f"{nm}\n{c:,}",ha="center",va="center",fontsize=7,color="white" if dark else "black")
        else: ax.text(x+w/2,y+0.36,f"{nm} {c:,}",ha="center",va="bottom",fontsize=6.5)
        x+=w
bar(3,[("all variable loci run",N,col["all"])])
bar(2,[("eligible (>=4 usable lengths)",nE,col["elig"]),("<4 usable lengths",nS,col["short"])])
bar(1,[("length-dependent",nD,col["dep"]),("independent of length",nI,col["ind"])])
bar(0,[("graded",g,col["g"]),("step-off",s,col["s"]),("unresolved",u,col["u"])])
ax.set_yticks([3,2,1,0]);ax.set_yticklabels(["Run","Eligibility","Length dependence","Shape"],fontsize=8)
ax.set_xlim(0,100);ax.set_ylim(-0.5,3.8);ax.set_xlabel("% of 12,017 variable loci",fontsize=8)
for sp in ("top","right"):ax.spines[sp].set_visible(False)
ax.set_title(f"Locus taxonomy (draft v2). Outlier set {oD+oI+oS}: {oD} length-dependent, {oI} independent, {oS} in <4-length box",fontsize=7.5)
plt.tight_layout()
plt.savefig(P+"outputs/figs/draft/fig2_taxonomy_funnel_draft_v2.png",dpi=250)
