# 291 Fig 2 panels D (one locus per ancestry) and E (four example loci) from saved per-level tables
# (271a: lvl_anc/<idx>_<g>.csv, lvl_unc/<idx>.csv; columns l=repeat units, m=sum weighted methylation, c=weight, n=alleles).
# Replaces 237/240, which needed ~/cohort_v2/arrays_roi (not on this VM). No shape labels or fits (dropped for Fig 2).
import sys,os;sys.path.insert(0,os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"));import fontguard
import numpy as np,pandas as pd,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
D=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(D)
from config import IN,OUT
F=OUT+"figs/";RUN=D+"outputs/run_2026-12-01/"
bed=[l.rstrip().split("\t") for l in open(IN+"trgt_v2/adv12034.trgt.bed")]
fin=set(pd.read_csv(D+"outputs/cpg_all/fig2_final_set_INTERNAL.csv").idx)
ANC=["afr","amr","eas","eur","sas"]   # group code g -> ancestry (verified against person_covariates)
COL={"afr":"#0072B2","eur":"#009E73","amr":"#CC79A7","eas":"#56B4E9","sas":"#555555"}
ORDER=["afr","eur","amr","eas","sas"];MINN=4
DLOC=int(os.environ.get("DLOC","4893"));ELOC=[int(x) for x in os.environ.get("ELOC","7271,5467,660,4759").split(",")]
assert DLOC in fin and all(j in fin for j in ELOC), "example loci must be in the final 230"
def lev(p):
    d=pd.read_csv(p);d=d[d.n>=MINN].sort_values("l");y=d.m/d.c
    return d.l.values,y.values,np.sqrt(np.clip(y*(1-y),1e-4,None)/d.n.values),d.n.values
def draw(ax,x,y,se,col):
    ax.errorbar(x,y,yerr=se,fmt="o",ms=3,color=col,ecolor=col,elinewidth=.7,capsize=0)
    ax.set_ylim(0,1.02);ax.tick_params(labelsize=7,length=2);[ax.spines[k].set_visible(False) for k in ("top","right")]
def motif(j):
    f=";".join(bed[j][3:]);import re as _re;m=_re.search(r"MOTIFS=([A-Za-z,]+)",f);return m.group(1) if m else ""
def lab(j): b=bed[j];return "%s:%s"%(b[0],format(int(b[1]),","))
# D
fig,axs=plt.subplots(2,3,figsize=(3.6,3.0),sharey=True);axs=axs.ravel()
xs=[]
for k,a in enumerate(ORDER):
    x,y,se,n=lev(RUN+"lvl_anc/%d_%d.csv"%(DLOC,ANC.index(a)));xs+=list(x)
    draw(axs[k],x,y,se,COL[a]);axs[k].set_title("%s (n = %s)"%(a.upper(),format(int(n.sum()),",")),fontsize=7,loc="left")
for k in range(5):
    axs[k].set_xlim(min(xs)-2,max(xs)+2)
    if k%3==0: axs[k].set_ylabel("Region methylation",fontsize=7)
    if k>=2: axs[k].set_xlabel("Repeat units",fontsize=7)
axs[5].axis("off");axs[5].text(0.05,0.5,"%s\n%s repeat"%(lab(DLOC),motif(DLOC)),fontsize=7,fontweight="bold",va="center")
fig.tight_layout();fig.savefig(F+"fig2_D.png",dpi=300,bbox_inches="tight");plt.close(fig);print("D saved",DLOC)
# E
fig,axs=plt.subplots(2,2,figsize=(3.6,3.0),sharey=True);axs=axs.ravel()
for k,j in enumerate(ELOC):
    x,y,se,n=lev(RUN+"lvl_unc/%d.csv"%j);draw(axs[k],x,y,se,"#0072B2")
    axs[k].set_title(lab(j),fontsize=7,loc="left",color="#0072B2",fontweight="bold")
    if k%2==0: axs[k].set_ylabel("Region methylation",fontsize=7)
    if k>=2: axs[k].set_xlabel("Repeat units",fontsize=7)
fig.tight_layout();fig.savefig(F+"fig2_E.png",dpi=300,bbox_inches="tight");plt.close(fig);print("E saved",ELOC)
