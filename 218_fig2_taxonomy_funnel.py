
import pandas as pd,numpy as np,os
import matplotlib;matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
P=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
t=pd.read_csv(P+"outputs/run_2026-12-01/taxonomy_final218_INTERNAL.csv")
N=len(t)
B=t.set_B
ld=t[B.isin(["LD","LD+outlier"])]
C={"graded":"#0072B2","step_off":"#E69F00","unclassified":"#56B4E9","indep":"#999999","inel":"#D9D9D9","nass":"#BDBDBD","out":"#D55E00"}
elig=t.eligible
called=elig&t.cls.notna()&(t.cls!="too_few_lengths")
rows=[]
# level: (label, [(name,count,color)])
L0=[("Variable loci run",[("12,017",N,"#4D4D4D")])]
nI=(~elig).sum();nE=elig.sum()
L1=[("Eligibility",[(">=4 allele lengths",nE,"#7F7F7F"),("<4 lengths (not eligible)",nI,C["inel"])])]
nns=(t.cls=="too_few_lengths")&elig
nns=int(((B=="not assessable (region <4 lengths)")|((t.cls=="too_few_lengths")&elig&t.OUT)).sum())
ncall=int(called.sum());nunc=int(((t.cls.isna())&elig).sum())
L2=[("Region test",[("not called",nunc,"#B3B3B3"),("region <4 lengths",nns,C["nass"]),("called",ncall,"#4D4D4D")])]
g=int((ld.cls=="graded").sum());s=int((ld.cls=="step_off").sum());u=int((ld.cls=="unclassified").sum())
ind=int(called.sum()-g-s-u)
L3=[("Class",[("graded",g,C["graded"]),("step-off",s,C["step_off"]),("shape unresolved, eta2>=0.25",u,C["unclassified"]),("independent of length",ind,C["indep"])])]
levels=L1+L2+L3
fig,ax=plt.subplots(figsize=(7.2,4.2))
ys=[3,2,1,0]
tot=[N,nE,ncall,ncall]
def bar(y,items,total,x0=0):
    x=x0
    for nm,c,col in items:
        w=c/N*100
        ax.barh(y,w,left=x,color=col,edgecolor="white",height=0.6)
        if w>6: ax.text(x+w/2,y,f"{nm}\n{c:,}",ha="center",va="center",fontsize=7,color="white" if col in ("#4D4D4D","#7F7F7F","#0072B2") else "black")
        else: ax.text(x+w/2,y+0.38,f"{nm} {c:,}",ha="left",va="bottom",fontsize=6,rotation=0)
        x+=w
bar(3,[("all loci",N,"#4D4D4D")],N)
bar(2,L1[0][1],N)
bar(1,L2[0][1],N)
bar(0,L3[0][1],N)
ax.set_yticks(ys);ax.set_yticklabels(["Variable loci run","Eligibility","Region test","Taxonomy (called)"],fontsize=8)
ax.set_xlim(0,100);ax.set_xlabel("% of 12,017 variable loci",fontsize=8)
for sp in ("top","right"):ax.spines[sp].set_visible(False)
ou=t[B.isin(["outlier","LD+outlier"])]
ax.set_title(f"Locus taxonomy (draft). Outlier set: {len(ou)} loci ({int((B=='LD+outlier').sum())} also length-dependent)",fontsize=8)
plt.tight_layout()
os.makedirs(P+"outputs/figs/draft",exist_ok=True)
plt.savefig(P+"outputs/figs/draft/fig2_taxonomy_funnel_draft_218.png",dpi=250)
print(N,nE,nI,nunc,nns,ncall,g,s,u,ind,len(ou))
