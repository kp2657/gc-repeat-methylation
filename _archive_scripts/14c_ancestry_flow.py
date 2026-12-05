# 14c: ancestry flow chart in the style of Figure 1A (compact rounded boxes, arrows, criteria below). Counts recomputed from allele_anc_meta_v2.csv.
import os,sys,shutil,datetime; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT
import numpy as np,pandas as pd,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from figlib import *
BLUE="#0072B2"; SKY="#56B4E9"; GRN="#009E73"; PUR="#CC79A7"; DELTA=0.02
oc=pd.read_csv(OUT+"fig1/outlier_calls_v4.csv"); M=pd.read_csv(OUT+"fig1/allele_anc_meta_v2.csv",index_col="idx")
s2=M[(M.q0<0.05)&(M.eff_m.abs()>=DELTA)]; s3=s2[s2.agree]; N=[oc.idx.nunique(),len(M),len(s2),len(s3)]; npos=int((s3.beta_m>0).sum()); nneg=int((s3.beta_m<0).sum()); print("counts",N,npos,nneg)
fmt=lambda n: format(n,",")
boxes=[(fmt(N[0]),"Variable repeats",BLUE,"white"),(fmt(N[1]),"Modeled in ≥ 2\nancestry groups",SKY,"black"),(fmt(N[2]),"Methylation change\n≥ 0.02",GRN,"white"),(fmt(N[3]),"Replicated across\nancestry groups",PUR,"black")]
rules=["≥ 200 alleles, ≥ 3 lengths,\nmodal allele ≤ 95%,\nin ≥ 2 ancestry groups","meta-analysis, FDR 5%,\nchange across length\nrange ≥ 0.02","≥ 2 groups with |z| > 2,\nnone significant in the\nopposite direction"]
fig=plt.figure(figsize=(7.2,1.9)); ax=fig.add_axes([0.01,0.02,0.98,0.96]); ax.set_xlim(0,100); ax.set_ylim(0,48); ax.axis("off")
bw=18.0; gw=(100-4*bw)/3; ytop=46; bh=15
for i,(n,l,c_,tc) in enumerate(boxes):
    x0=i*(bw+gw); ax.add_patch(FancyBboxPatch((x0,ytop-bh),bw,bh,boxstyle="round,pad=0,rounding_size=1.0",fc=c_,ec="none"))
    ax.text(x0+bw/2,ytop-bh*0.33,n,ha="center",va="center",fontsize=8,fontweight="bold",color=tc); ax.text(x0+bw/2,ytop-bh*0.72,l,ha="center",va="center",fontsize=7,color=tc,linespacing=1.05)
    if i<3:
        ax.annotate("",xy=(x0+bw+gw-0.5,ytop-bh/2),xytext=(x0+bw+0.5,ytop-bh/2),arrowprops=dict(arrowstyle="-|>",color="#444444",lw=0.8))
        ax.text(x0+bw+gw/2,ytop-bh-2.5,rules[i],ha="center",va="top",fontsize=7,color="#555555",linespacing=1.05)
ax.text(3*(bw+gw)+bw/2,ytop-bh-16.5,"%d: longer = more methylated\n%d: longer = less methylated"%(npos,nneg),ha="center",va="top",fontsize=7,color="#555555",linespacing=1.05)
ar=OUT+"figs/_archive/"; os.makedirs(ar,exist_ok=True)
for f in ("figS_ancestry_flow.png","figS_ancestry_flow.pdf"):
    if os.path.exists(OUT+"figs/"+f): shutil.move(OUT+"figs/"+f,ar+f.replace("flow","flow_v1_with_paired_track")); open(ar+"MANIFEST.txt","a").write("%s\t%s\tsuperseded by Fig-1A-style flow chart without paired-test track\n"%(datetime.date.today(),f))
fig.savefig(OUT+"figs/figS_ancestry_flow.png",dpi=300); fig.savefig(OUT+"figs/figS_ancestry_flow.pdf"); print("done")