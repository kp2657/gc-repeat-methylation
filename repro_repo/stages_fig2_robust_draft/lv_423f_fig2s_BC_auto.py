
import sys,os,glob
sys.path.insert(0,os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/repro_repo/stages_fig2_robust_draft"))
import fontguard
import numpy as np,pandas as pd
from scipy.stats import norm
import matplotlib;matplotlib.use("Agg")
import matplotlib.pyplot as plt
H=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/repro_repo/stages_fig2_robust_draft/");C=H+"outputs/cpg_all/";F=H+"outputs/figs/"
AN=["AFR","AMR","EAS","EUR","SAS"];PASS,FAIL="#D55E00","#B3B3B3"
e=pd.read_csv(C+"fig2_rep_by_eta_loci_robustvar_INTERNAL.csv");e=e[e.eta2p>=0.10].copy()
r3=pd.read_csv(C+"permscan_final_INTERNAL.csv")[["idx","sign"]].rename(columns={"sign":"dsign"}).drop_duplicates("idx")
a=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(C+"ancslope_relaxHigh_s*_INTERNAL.csv")+glob.glob(C+"ancslope_relax177_s*_INTERNAL.csv"))]).drop_duplicates("idx")
r4=pd.read_csv(C+"fig2_rep4_robustvar_INTERNAL.csv")[["idx","rep"]].rename(columns={"rep":"rep4"});_nr3=pd.read_csv('/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pilot/new_methyl/permscan/permscan_new444_all_INTERNAL.csv')[["idx","sign"]].rename(columns={"sign":"dsign"});_nr3["idx"]=_nr3.idx+100000;_na=pd.concat([pd.read_csv(x) for x in sorted(glob.glob('/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pilot/new_methyl/permscan/ancslope_new_s*_INTERNAL.csv'))]).drop_duplicates("idx");_na["idx"]=_na.idx+100000;r3=pd.concat([r3,_nr3]).drop_duplicates("idx");a=pd.concat([a,_na]).drop_duplicates("idx");d=e[["idx"]].merge(r3,on="idx").merge(a,on="idx").merge(r4,on="idx");d["rep"]=d.rep4.astype(bool);import sys;sys.path.insert(0,os.getcwd());from config import IN;_bd=[l.split(chr(9))[0] for l in open('/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/repro_repo/stages_fig2_robust_draft/outputs/cpg_all/adv_plus_new.trgt.bed')];d=d[d.idx.astype(int).map(lambda i:_bd[i] not in ("chrX","chrY","chrM"))].copy()
NT=len(d);NR=int(d.rep.sum());print("testable",NT,"replicated",NR)
YMAX=1e4
def nlp(z):return np.abs(z)   # y = |z| (P values not reportable at this n)
def vol(ax,x,y,ps,s=2):
    x=np.asarray(x,float);y=np.asarray(y,float)
    ax.scatter(x[~ps],y[~ps],s=s,color=FAIL,lw=0,alpha=.6,rasterized=True)
    ax.scatter(x[ps],y[ps],s=s,color=PASS,lw=0,alpha=.6,rasterized=True)
    ax.axhline(1.96,color="0.3",lw=.6,ls="--");ax.axvline(0,color="0.6",lw=.5);ax.set_yscale("log");ax.set_ylim(0.5,max(np.nanmax(y)*1.5,10))
    ax.tick_params(labelsize=7,length=2);[ax.spines[k].set_visible(False) for k in ("top","right")]
fig,axs=plt.subplots(2,3,figsize=(2.8,3.0));axs=axs.ravel()
XL="Signed slope"
for k,nm in enumerate(AN):
    ax=axs[k];ok=(d["n_%d"%k].fillna(0)>=6).values&np.isfinite(d["se_%d"%k].values)
    x=d["beta_%d"%k].values;y=nlp(d["z_%d"%k].values)
    ps=d.rep.values&(d["z_%d"%k].values*d.dsign.values>1.96)
    vol(ax,x[ok],y[ok],ps[ok]);ax.set_xlim(-1,1)
    ax.set_title("%s (%s loci)"%(nm,format(int(ok.sum()),",")),fontsize=7,pad=2)
    if k%3==0:ax.set_ylabel("|z|",fontsize=7)
    if k>=2:ax.set_xlabel(XL,fontsize=7)
axs[5].axis("off");axs[5].scatter([],[],s=8,color=PASS,label="replicates");axs[5].scatter([],[],s=8,color=FAIL,label="does not");axs[5].legend(fontsize=7,frameon=False,loc="center",handlelength=0.8)
fig.tight_layout(pad=0.4);fig.savefig(F+"fig2lv_C.png",dpi=300);plt.close(fig)
# meta: inverse-variance across ancestries with n>=100
num=np.zeros(NT);den=np.zeros(NT)
for k in range(5):
    ok=(d["n_%d"%k].fillna(0)>=6).values&np.isfinite(d["se_%d"%k].values)&(d["se_%d"%k].values>0)
    w=np.where(ok,1/np.where(ok,d["se_%d"%k].values,1)**2,0);num+=w*np.nan_to_num(d["beta_%d"%k].values);den+=w
mb=num/np.maximum(den,1e-12);mz=mb*np.sqrt(den)
fig,ax=plt.subplots(figsize=(2.2,3.0))
YMAX=5e4;vol(ax,mb,nlp(mz),d.rep.values,s=3);ax.set_xlim(-1,1)
ax.set_xlabel("Signed slope on repeat length\n(meta-analysis; negative =\nmethylation falls with length)",fontsize=7);ax.set_ylabel("|z| (meta-analysis)",fontsize=7)
ax.text(0.03,0.96,"%s of %s testable loci replicate"%(format(NR,","),format(int(pd.read_csv(C+"fig2_funnel_counts_robustvar_INTERNAL.csv").set_index("step").n["testable"]),",")),transform=ax.transAxes,ha="left",va="top",fontsize=7)
fig.tight_layout(pad=0.4);fig.savefig(F+"fig2lv_B.png",dpi=300);plt.close(fig)
print("ymax",float(nlp(mz).max()))
