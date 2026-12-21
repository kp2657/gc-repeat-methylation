import os,sys,numpy as np,pandas as pd
import matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from statsmodels.stats.multitest import multipletests
L=open(os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/repro_repo/stages_fig2_robust_draft/lv_423b_fig2sa_HK_features_auto.py")).read().split(chr(10))
k=[i for i,l in enumerate(L) if l.startswith("g=ass.idx.isin")][0]
exec(chr(10).join(L[:k]))
mot=a2.CanonicalMotif.fillna("NA").values
rep=pd.read_csv(C+"fig2_rep4_robustvar_INTERNAL.csv");REP=set(rep[rep.rep==True].idx.astype(int))
ids=ass.idx.astype(int).values;gS=np.isin(ids,fin.idx.astype(int).values);gR=np.isin(ids,list(REP));assert gS.sum()==len(fin) and (gS<=gR).all(),(gS.sum(),gR.sum())
print("replicated in assessable",int(gR.sum()));pd.DataFrame({"k":["det","rep"],"n":[len(ass),int(gR.sum())]}).to_csv(C+"fig2lv_legend_counts_INTERNAL.csv",index=False)
cnt=pd.Series(mot[ok]).value_counts();MO=[m for m,n in cnt.items() if n>=0.01*len(ass) and m!="NA"]
EL=["Promoter","5′ UTR","Exon","Intron","3′ UTR","Intergenic","CpG island","Prom. + island"]
FE=dict(F);FM={m:(mot==m)&ok for m in MO}
def fe(g,ref,x):
    A=int((g&x).sum());B=int((g&~x).sum());Cc=int((ref&x).sum());Dd=int((ref&~x).sum())
    p=fisher_exact([[A,B],[Cc,Dd]])[1];o=(A+.5)*(Dd+.5)/((B+.5)*(Cc+.5));se=np.sqrt(1/(A+.5)+1/(B+.5)+1/(Cc+.5)+1/(Dd+.5))
    return o,o*np.exp(-1.96*se),o*np.exp(1.96*se),p
CMP=[("rep_vs_ass",gR,~gR),("susie_vs_ass",gS,~gS),("susie_vs_rep",gS,gR&~gS)]
rows=[]
for nm,x in list(FE.items())+list(FM.items()):
    r=dict(feature=nm,pct_ass=100*(x.sum())/len(ass),pct_rep=100*(gR&x).sum()/gR.sum(),pct_susie=100*(gS&x).sum()/gS.sum())
    for cn,g,ref in CMP:
        o,lo,hi,p=fe(g,ref,x);r[cn+"_OR"]=o;r[cn+"_lo"]=lo;r[cn+"_hi"]=hi;r[cn+"_p"]=p
    rows.append(r)
T=pd.DataFrame(rows).set_index("feature")
for cn,_,_ in CMP:
    for grp,names in (("el",EL),("mo",MO)):
        T.loc[names,cn+"_q"]=multipletests(T.loc[names,cn+"_p"],method="fdr_bh")[1]
T.to_csv(C+"fig2lv_HK_three_INTERNAL.csv");print(T[["pct_ass","pct_rep","pct_susie","rep_vs_ass_OR","susie_vs_ass_OR","susie_vs_rep_OR"]].round(2).to_string())
CA_,CR,CS="#B3B3B3","#7FB8DA","#0072B2";FC={"rep_vs_ass":CR,"susie_vs_ass":CS,"susie_vs_rep":"#222222"}
plt.rcParams.update({"font.size":8,"axes.linewidth":0.5,"pdf.fonttype":42})
fig,ax=plt.subplots(1,4,figsize=(7.6,2.9),gridspec_kw=dict(width_ratios=[1.15,0.85,1.15,0.85],wspace=0.95))
def bars(a,fe_,title):
    y=np.arange(len(fe_))[::-1]
    for off,col,key in ((0.27,CA_,"pct_ass"),(0,CR,"pct_rep"),(-0.27,CS,"pct_susie")):a.barh(y+off,T.loc[fe_,key],0.26,color=col,lw=0)
    a.set_yticks(y);a.set_yticklabels(fe_,fontsize=8);a.set_xlabel("% of loci",fontsize=8);a.set_title(title,fontsize=8,loc="left");a.tick_params(length=2,width=0.5,labelsize=8)
    for s in("top","right"):a.spines[s].set_visible(False)
def forest(a,fe_):
    y=np.arange(len(fe_))[::-1]
    for off,(cn,_,_) in zip((0.27,0,-0.27),CMP):
        o=T.loc[fe_];sig=(o[cn+"_q"]<0.05).values
        a.errorbar(o[cn+"_OR"],y+off,xerr=[o[cn+"_OR"]-o[cn+"_lo"],o[cn+"_hi"]-o[cn+"_OR"]],fmt="none",ecolor=FC[cn],lw=0.7,capsize=1)
        a.scatter(o[cn+"_OR"][sig],(y+off)[sig],s=9,color=FC[cn],zorder=3);a.scatter(o[cn+"_OR"][~sig],(y+off)[~sig],s=9,facecolor="white",edgecolor=FC[cn],lw=0.7,zorder=3)
    a.axvline(1,color="#888888",lw=0.5,ls="--");a.set_xscale("log");a.set_xlim(0.1,10);a.set_yticks(y);a.set_yticklabels([]);a.set_xlabel("odds ratio",fontsize=8);a.tick_params(length=2,width=0.5,labelsize=8)
    for s in("top","right"):a.spines[s].set_visible(False)
bars(ax[0],EL,"Genomic element");forest(ax[1],EL);bars(ax[2],MO,"Repeat motif (>=1% of detected repeats)");forest(ax[3],MO)
ax[1].set_yticks(np.arange(len(EL))[::-1]);ax[1].set_yticklabels(EL,fontsize=8);ax[3].set_yticks(np.arange(len(MO))[::-1]);ax[3].set_yticklabels(MO,fontsize=8)
for a,t in zip(ax,"HIJK"):a.text(-0.05,1.12,t,transform=a.transAxes,fontsize=10,fontweight="bold",va="bottom",ha="right")
h1=[Patch(color=CA_,label="Detected (%d)"%len(ass)),Patch(color=CR,label="Replicated (%d)"%int(gR.sum())),Patch(color=CS,label="Independent (SuSiE) (%d)"%len(fin))]
h2=[Line2D([],[],color=CR,marker="o",ms=4,lw=0.7,label="replicated vs other detected"),Line2D([],[],color=CS,marker="o",ms=4,lw=0.7,label="SuSiE vs other detected"),Line2D([],[],color="#222222",marker="o",ms=4,lw=0.7,label="SuSiE vs other replicated"),Line2D([],[],color="#555555",marker="o",ms=4,mfc="white",lw=0,label="open = BH q>=0.05")]
l1=fig.legend(handles=h1,loc="lower left",ncol=3,frameon=False,fontsize=7,bbox_to_anchor=(0.02,0.0))
fig.legend(handles=h2,loc="lower right",ncol=2,frameon=False,fontsize=7,bbox_to_anchor=(0.99,0.0))
fig.subplots_adjust(left=0.11,right=0.99,top=0.9,bottom=0.3)
fig.savefig(HERE+"outputs/figs/fig2lv_HK.png",dpi=300);print("saved")
