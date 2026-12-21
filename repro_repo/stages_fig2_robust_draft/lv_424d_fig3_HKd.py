import pandas as _pd
N_FIN=len(_pd.read_csv("outputs/cpg_all/fs417lv_final43_calls_INTERNAL.csv"))
import sys,os;sys.path.insert(0,os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"));import fontguard
import numpy as np,pandas as pd,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
D=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
T=pd.read_csv(D+"outputs/cpg_all/fig3lv_HKgain_three_INTERNAL.csv").set_index("feature")
EL=["Promoter","5\u2032 UTR","Exon","Intron","3\u2032 UTR","Intergenic","CpG island","Prom. + island"]
MO=[f for f in T.index if f not in EL and T.loc[f,"pct_susie"]>0];MO=sorted(MO,key=lambda f:-T.loc[f,"pct_susie"]);print("MOTIFS",MO)
plt.rcParams.update({"font.size":8,"axes.linewidth":0.5,"pdf.fonttype":42})
CA_,CR,CS="#B3B3B3","#56B4E9","#009E73";BLK="#222222"
fig,axs=plt.subplots(1,4,figsize=(7.6,2.9),gridspec_kw=dict(width_ratios=[1.15,0.85,1.15,0.85],wspace=1.0,hspace=0.55))
def bars(a,fe_,series,title):
    y=np.arange(len(fe_))[::-1];n=len(series);w=0.8/n
    for i,(key,col) in enumerate(series):a.barh(y+(n-1)/2*w-i*w,T.loc[fe_,key],w*0.92,color=col,lw=0)
    a.set_yticks(y);a.set_yticklabels(fe_,fontsize=8);a.set_xlabel("% of loci",fontsize=8);a.set_title(title,fontsize=8,loc="left");a.tick_params(length=2,width=0.5,labelsize=8)
    for s in("top","right"):a.spines[s].set_visible(False)
def forest(a,fe_,cmps):
    y=np.arange(len(fe_))[::-1];n=len(cmps);w=0.5/n
    for i,(cn,col) in enumerate(cmps):
        o=T.loc[fe_];yy=y+(n-1)/2*w-i*w*1.2;sig=(o[cn+"_q"]<0.05).values
        a.errorbar(o[cn+"_OR"],yy,xerr=[o[cn+"_OR"]-o[cn+"_lo"],o[cn+"_hi"]-o[cn+"_OR"]],fmt="none",ecolor=col,lw=0.7,capsize=1)
        a.scatter(o[cn+"_OR"][sig],yy[sig],s=9,color=col,zorder=3);a.scatter(o[cn+"_OR"][~sig],yy[~sig],s=9,facecolor="white",edgecolor=col,lw=0.7,zorder=3)
    a.axvline(1,color="#888888",lw=0.5,ls="--");a.set_xscale("log");a.set_xlim(0.05,20);a.set_yticks(y);a.set_yticklabels(fe_,fontsize=8);a.set_xlabel("odds ratio",fontsize=8);a.tick_params(length=2,width=0.5,labelsize=8)
    for s in("top","right"):a.spines[s].set_visible(False)
R1=[("pct_ass",CA_),("pct_rep",CR)];C1=[("rep_vs_ass",CR)]
R2=[("pct_ass",CA_),("pct_rep",CR),("pct_susie",CS)];C2=[("susie_vs_ass",CS),("susie_vs_rep",BLK)]
R2=[("pct_ass",CA_),("pct_susie",CS)];C2=[("susie_vs_ass",CS)]  # 2026-12-06: Independent of lead SNP vs assessable only (Kenneth)
bs,cs=R2,C2
bars(axs[0],EL,bs,"Genomic element");forest(axs[1],EL,cs);bars(axs[2],MO,bs,"Repeat motif (present in final calls)");forest(axs[3],MO,cs)
for a,t in zip(axs.ravel(),"EFGH"):a.text(-0.08,1.14,t,transform=a.transAxes,fontsize=10,fontweight="bold",va="bottom",ha="right")
P=lambda c,l:Patch(color=c,label=l);Ln=lambda c,l:Line2D([],[],color=c,marker="o",ms=4,lw=0.7,label=l);OP=Line2D([],[],color="#555555",marker="o",ms=4,mfc="white",lw=0,label="open: BH q >= 0.05")
fig.subplots_adjust(left=0.1,right=0.99,top=0.88,bottom=0.32)
H1=[P(CA_,"Variable repeats (11,258)"),P(CR,"Replicated (692)"),Ln(CR,"Replicated vs other variable repeats"),OP]
H2=[P(CA_,"Tested loci (%s)"%open(os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/cpg_all/fig3lv_HKgain_nbase.txt")).read()),P(CS,"Final gain (%d)"%N_FIN),Ln(CS,"Final gain vs other loci"),OP]
fig.canvas.draw()
for hh,nc in ((H2,4),):
    y0=min(axs[k].get_position().y0 for k in range(4))
    fig.legend(handles=hh,loc="upper center",ncol=nc,frameon=False,fontsize=7,bbox_to_anchor=(0.55,y0-0.17),handlelength=1.4,columnspacing=1.6)
fig.savefig(D+"outputs/figs/fig3lv_HKgain.png",dpi=300,bbox_inches="tight",pad_inches=0.05);print("saved")
