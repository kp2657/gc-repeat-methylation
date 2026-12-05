import sys,os;sys.path.insert(0,os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline'));import fontguard
import os,sys
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/"); sys.path.insert(0,HERE)
import numpy as np,pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from figlib import *
ns={}; _src=open(HERE+"227_fig2_funnel_A2.py").read().split(chr(10)); _k=[i for i,l in enumerate(_src) if l.startswith("fig=plt.figure")][0]; exec(chr(10).join(_src[:_k]),ns)
N,A,NA,IND,LDn,G,S,I=[ns[k] for k in ("N","A","NA","IND","LDn","G","S","I")]
OUTL=int(ns["ld"].idx.isin(set(pd.read_csv(HERE+"outputs/fig1/outlier_calls_v4.csv").query("outlier").idx)).sum())
print("A numbers",N,A,NA,IND,LDn,G,S,I,"LD outliers",OUTL,flush=True)
rg_=pd.read_csv(HERE+"outputs/run_2026-12-01/regshape226_merged_INTERNAL.csv"); NCALL=len(set(rg_.idx.astype(int))&set(int(x) for x in ns["nass"]))
REP=set(pd.read_csv(HERE+"outputs/run_2026-12-01/fig2_replicated_INTERNAL.csv").idx.astype(int)); ldr=pd.read_csv(HERE+"outputs/run_2026-12-01/fig2_final_ld_INTERNAL.csv"); ldr=ldr[ldr.idx.astype(int).isin(REP)]
NREP=len(REP&set(int(x) for x in ns["nass"])); LDn=len(ldr); G=int((ldr.cls=="graded").sum()); S=int((ldr.cls=="step_off").sum()); I=int((ldr.cls=="irregular").sum())
OUTL=int(ldr.idx.isin(set(pd.read_csv(HERE+"outputs/fig1/outlier_calls_v4.csv").query("outlier").idx)).sum())
print("funnel",N,A,NCALL,NREP,LDn,G,S,I,"outl",OUTL,flush=True)
steps=[("Variable repeats",N),("Assessable",A),("Detected (length effect)",NCALL),("Replicated across ancestries",NREP),("Length-dependent",LDn)]
rules=["≥ 4 lengths, each with@≥ 4 haplotypes@(%s not assessable)"%format(NA,","),"detection gate: same-sign@length effect in both@person halves@(%s not detected)"%format(A-NCALL,","),"ancestry meta-analysis:@p < 0.05, same direction@(%s not replicated or@not testable)"%format(NCALL-NREP,","),"shape gate: graded / step-off@or η² ≥ 0.25@(%s replicated, not@length-dependent)"%format(NREP-LDn,",")]
fig=plt.figure(figsize=(2.9,7.4)); ax=fig.add_axes([0.01,0.01,0.98,0.98]); ax.set_xlim(0,100); ax.set_ylim(0,100); ax.axis("off")
n=len(steps); bh=6.0; bw=62.0; gap=10.0; top=99.0
for i,(lab,cnt) in enumerate(steps):
    y0=top-(i+1)*bh-i*gap; last=(i==n-1)
    ax.add_patch(FancyBboxPatch((0,y0),bw,bh,boxstyle="round,pad=0,rounding_size=1.5",fc="#D9D9D9" if last else "#F2F2F2",ec="#333333" if last else "#8C8C8C",lw=0.7))
    ax.text(bw/2,y0+bh*0.66,format(cnt,","),ha="center",va="center",fontsize=8,fontweight="bold"); ax.text(bw/2,y0+bh*0.27,lab,ha="center",va="center",fontsize=7)
    if i<n-1:
        ax.annotate("",xy=(bw/2,y0-gap+0.4),xytext=(bw/2,y0-0.4),arrowprops=dict(arrowstyle="-|>",color="#555555",lw=0.8,shrinkA=0,shrinkB=0))
        ax.text(bw/2+3,y0-gap/2,rules[i].replace("@",chr(10)),ha="left",va="center",fontsize=7,color="#444444",linespacing=1.25)
ylast=top-n*bh-(n-1)*gap
cls=[("Graded",G,"#FBEBCB","#E69F00"),("Step-off",S,"#D6E8F5","#0072B2"),("Irregular",I,"#EEEEEE","#999999")]
cy=ylast-12.0; cw=19.5; xs=[0,21.25,42.5]
for (lab,cnt,fc,ec),x0 in zip(cls,xs):
    ax.add_patch(FancyBboxPatch((x0,cy),cw,bh+1,boxstyle="round,pad=0,rounding_size=1.5",fc=fc,ec=ec,lw=0.9))
    ax.text(x0+cw/2,cy+(bh+1)*0.66,format(cnt,","),ha="center",va="center",fontsize=8,fontweight="bold"); ax.text(x0+cw/2,cy+(bh+1)*0.27,lab,ha="center",va="center",fontsize=7)
    ax.annotate("",xy=(x0+cw/2,cy+bh+1+0.4),xytext=(bw/2,ylast-0.4),arrowprops=dict(arrowstyle="-|>",color="#555555",lw=0.8,shrinkA=0,shrinkB=0))
ax.text(bw/2,ylast-6.0,"%d also Fig. 1 outliers"%OUTL,ha="center",va="center",fontsize=7,color="#444444") if False else None
ax.text(0,cy-9,"%d of the %s length-\ndependent loci are\nFig. 1 outlier repeats"%(OUTL,format(LDn,",")),ha="left",va="center",fontsize=7,color="#444444")
ax.text(-1,102,"A",fontsize=10,fontweight="bold",va="bottom")
PAL.save(fig,HERE+"outputs/figs/fig2v4_A",dpi=300)
print("saved A")
