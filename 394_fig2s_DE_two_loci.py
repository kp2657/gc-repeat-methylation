"""394: Fig 2 D and E as two per-ancestry panels for two different loci; locus name + motif at top-left. Writes outputs/figs/fig2s_D.png, fig2s_E.png (does not touch fig2_D/E.png)."""
import sys,os,re;sys.path.insert(0,os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"));import fontguard
import numpy as np,pandas as pd,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
D=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(D)
from config import IN,OUT
F=OUT+"figs/";RUN=D+"outputs/run_2026-12-01/"
bed=[l.rstrip().split("\t") for l in open(IN+"trgt_v2/adv12034.trgt.bed")]
fin=set(pd.read_csv(D+"outputs/cpg_all/fig2_final_set_susie_INTERNAL.csv").idx)
ANC=["afr","amr","eas","eur","sas"];COL={"afr":"#0072B2","eur":"#009E73","amr":"#CC79A7","eas":"#56B4E9","sas":"#555555"};ORDER=["afr","eur","amr","eas","sas"];MINN=4
def lab(j):b=bed[j];return "%s:%s"%(b[0],format(int(b[1]),","))
def motif(j):
    m=re.search(r"MOTIFS=([A-Za-z,]+)",";".join(bed[j][3:]));return m.group(1) if m else ""
def lev(p):
    d=pd.read_csv(p);d=d[d.n>=MINN].sort_values("l");y=d.m/d.c
    return d.l.values,y.values,np.sqrt(np.clip(y*(1-y),1e-4,None)/d.n.values),d.n.values
def ok(j):return all(os.path.exists(RUN+"lvl_anc/%d_%d.csv"%(j,g)) for g in range(5))
J1=4893;J2=6957
print("D",J1,lab(J1),J1 in fin,ok(J1),"E",J2,J2 and lab(J2),J2 in fin,J2 and ok(J2),flush=True)
def panel(j,name):
    fig,axs=plt.subplots(1,5,figsize=(7.4,2.0),sharey=True);axs=axs.ravel();xs=[]
    for k,a in enumerate(ORDER):
        x,y,se,n=lev(RUN+"lvl_anc/%d_%d.csv"%(j,ANC.index(a)));xs+=list(x)
        axs[k].errorbar(x,y,yerr=se,fmt="o",ms=3,color=COL[a],ecolor=COL[a],elinewidth=.7,capsize=0);axs[k].set_ylim(0,1.02);axs[k].tick_params(labelsize=7,length=2);axs[k].spines[['top','right']].set_visible(False)
        axs[k].set_title("%s (n = %s)"%(a.upper(),format(int(n.sum()),",")),fontsize=7,loc="left")
    for k in range(5):
        axs[k].set_xlim(min(xs)-2,max(xs)+2)
        if k==0:axs[k].set_ylabel("Region methylation",fontsize=8)
        axs[k].set_xlabel("Repeat units",fontsize=8)
    fig.tight_layout(rect=(0,0,1,0.9));fig.text(0.0,0.995,"%s  %s repeat"%(lab(j),motif(j)),fontsize=7,fontweight="bold",ha="left",va="top")
    fig.savefig(F+name,dpi=300,bbox_inches="tight");plt.close(fig);print("saved",name,j)
panel(J1,"fig2s_D.png")
if J2 is not None and ok(J2):panel(J2,"fig2s_E.png")
