"""311: Fig 3 (methylation-first route), stage-1 panels A (funnel), E (feature/motif composition), F (enrichment). Autosomes only.
Final set = enrich135 BH<0.05 AND repeat effect given lead SNP keeps sign with BH<0.05 (310_fig3_condition.py; fixed 2026-12-08, 'middle rule').
Background for E/F = other tested autosomal loci. Writes outputs/figs/fig3v17_stage1_AEF.png/.pdf and outputs/cpg_all/fig3_AEF_cpgfirst_features_INTERNAL.csv"""
import os,sys,glob,numpy as np,pandas as pd
HERE=os.path.dirname(os.path.abspath(__file__))+"/";sys.path.insert(0,HERE);import fontguard
import matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from scipy.stats import fisher_exact
L=open(HERE+"269a_fig2_HK_features.py").read().split(chr(10));k=[i for i,l in enumerate(L) if l.startswith("g=ass.idx.isin")][0]
exec(chr(10).join(L[:k]))   # defines ass, a2, F (genomic element booleans), ok, reg, C, OUT, IN ...
C=HERE+"outputs/cpg_all/";FG=HERE+"outputs/figs/"
cat=pd.read_csv(HERE+"outputs/fig1/variable_repeat_flags.csv");auto=cat.chrom.astype(str).str.match(r"^chr[0-9]+$")
var_auto=int((auto&(cat.variable.astype(bool))).sum())
calls=pd.read_csv(C+"run133d_all_calls_INTERNAL.csv",usecols=["idx"]);ai=set(cat[auto].bed_idx)
n_calls=len(set(calls.idx)&ai)
e=pd.read_csv(C+"enrich135_all_INTERNAL.csv");e=e[e.idx.isin(ai)];n_test=len(e);hit=set(e[e.bh<0.05].idx)
cond=pd.read_csv("/home/jupyter/fig3_cond_all_INTERNAL.csv");n_cond=len(cond);fin=set(cond[cond.r2].idx)
print("funnel",var_auto,n_calls,n_test,len(hit),n_cond,len(fin))
import glob
called_=pd.read_csv(C+"cpgfirst_called_final_INTERNAL.csv");fin=set(called_.idx)
scored=set(pd.concat([pd.read_csv(f,usecols=["idx"]) for f in glob.glob(C+"cpgfirst_null_s*_INTERNAL.csv")]).idx)&ai
outl=set(pd.read_csv(HERE+"outputs/fig1/outlier_allele_counts.csv",usecols=["idx"]).idx)&ai
hit=fin;n_cond=len(scored)
FUN=[(var_auto,"Variable repeats","autosomal, at least\n4 distinct lengths"),(len(outl),"Fig 1 outlier loci","outlier-length alleles\n(Fig 1)"),(len(scored),"Scored","usable flank methylation,\nCpG-first scan"),(len(fin),"Flank shift","region of CpG change,\nnull FDR 1.2%")]
ids=ass.idx.astype(int).values;tested=np.isin(ids,list(scored));g=np.isin(ids,list(fin));bg=tested&~g
mot=a2.CanonicalMotif.fillna("NA").astype(str).str.upper().values
def has(m,s): return any(c in m for c in s)
Fm={e_:v&tested for e_,v in F.items()}
M={"Motif with A/T":np.array([has(m,"AT") for m in mot]),"Motif without A/T":np.array([not has(m,"AT") for m in mot]),"Motif with CpG":np.array(["CG" in (m+m) for m in mot]),"Motif without CpG":np.array(["CG" not in (m+m) for m in mot])}
fig2=set(pd.read_csv(C+"fig2_final_set_independent_INTERNAL.csv").idx);M["In Fig 2 final set"]=np.isin(ids,list(fig2))
for m in ["CG","CCG","AC","AGGG"]: M["Motif "+m]=(mot==m)
FF={**F,**M};rows=[]
for kf_,x in FF.items():
    x=np.asarray(x)&ok if kf_ in F else np.asarray(x)
    A=int((g&x).sum());B=int((g&~x).sum());Cc=int((bg&x).sum());Dd=int((bg&~x).sum())
    o,p=fisher_exact([[A,B],[Cc,Dd]]);orr=(A+.5)*(Dd+.5)/((B+.5)*(Cc+.5));se=np.sqrt(1/(A+.5)+1/(B+.5)+1/(Cc+.5)+1/(Dd+.5))
    rows.append(dict(feature=kf_,n_group=int(g.sum()),k_group=A,pct_group=100*A/max(g.sum(),1),n_other=int(bg.sum()),k_other=Cc,pct_other=100*Cc/max(bg.sum(),1),OR=orr,lo=np.exp(np.log(orr)-1.96*se),hi=np.exp(np.log(orr)+1.96*se),p=p))
R=pd.DataFrame(rows);R.to_csv(C+"fig3_AEF_features_INTERNAL.csv",index=False)
dm=dict(zip(called_.idx,called_.dir));gd=np.array([dm.get(i,"") for i in ids]);rows2=[]
for gn in ["gain","loss"]:
    gg=(gd==gn)
    for kf_,x in FF.items():
        x=np.asarray(x)&ok if kf_ in F else np.asarray(x)
        A=int((gg&x).sum());B=int((gg&~x).sum());Cc=int((bg&x).sum());Dd=int((bg&~x).sum())
        o,p=fisher_exact([[A,B],[Cc,Dd]]);orr=(A+.5)*(Dd+.5)/((B+.5)*(Cc+.5));se=np.sqrt(1/(A+.5)+1/(B+.5)+1/(Cc+.5)+1/(Dd+.5))
        rows2.append(dict(group=gn,feature=kf_,n_group=int(gg.sum()),k_group=A,pct_group=100*A/max(gg.sum(),1),n_other=int(bg.sum()),k_other=Cc,pct_other=100*Cc/max(bg.sum(),1),OR=orr,lo=np.exp(np.log(orr)-1.96*se),hi=np.exp(np.log(orr)+1.96*se),p=p))
pd.DataFrame(rows2).to_csv(C+"fig3_EF_split_cpgfirst_INTERNAL.csv",index=False)

BR="#A65E00";GR="#B3B3B3"
fig=plt.figure(figsize=(7.6,6.2));gs=fig.add_gridspec(1,3,width_ratios=[1.45,1.25,0.8],wspace=0.9)
ax=fig.add_subplot(gs[0]);ax.set_xlim(-1,100);ax.set_ylim(0,100);ax.axis("off")
bw,bh,gap,top=44,8.2,7.0,98;n=len(FUN)
for i,(cnt,lab,rule) in enumerate(FUN):
    y0=top-(i+1)*bh-i*gap;last=i==n-1
    ax.add_patch(FancyBboxPatch((0,y0),bw,bh,boxstyle="round,pad=0,rounding_size=1.5",fc=BR if last else "#8C8C8C",ec="none"))
    ax.text(bw/2,y0+bh*0.68,format(cnt,","),ha="center",va="center",fontsize=7,color="white",fontweight="bold");ax.text(bw/2,y0+bh*0.28,lab,ha="center",va="center",fontsize=6,color="white")
    if not last:
        ax.annotate("",xy=(bw/2,y0-gap+0.2),xytext=(bw/2,y0),arrowprops=dict(arrowstyle="-|>",color="#555",lw=0.7));ax.text(bw/2+3,y0-gap/2,rule,ha="left",va="center",fontsize=6,color="#333")
fig.text(0.02,0.97,"A",fontsize=10,fontweight="bold")
feats=list(R.feature);y=np.arange(len(feats))[::-1]
axE=fig.add_subplot(gs[1]);axE.barh(y+0.2,R.pct_other,0.38,color=GR,lw=0);axE.barh(y-0.2,R.pct_group,0.38,color=BR,lw=0)
axE.set_yticks(y);axE.set_yticklabels(feats,fontsize=7);axE.set_xlabel("% of loci",fontsize=7);axE.tick_params(labelsize=7,length=2);[axE.spines[s].set_visible(False) for s in ("top","right")]
axE.set_title("Genomic feature and motif class",fontsize=7)
axE.legend(handles=[plt.Rectangle((0,0),1,1,color=BR),plt.Rectangle((0,0),1,1,color=GR)],labels=["CpG-first flank shift (n=%d)"%int(g.sum()),"Other tested loci (n=%s)"%format(int(bg.sum()),",")],loc="upper center",bbox_to_anchor=(0.45,-0.09),frameon=False,fontsize=7)
axF=fig.add_subplot(gs[2]);axF.set_xscale("log");axF.axvline(1,color="#555",lw=0.6,ls="--")
for yi,r in zip(y,R.itertuples()):
    sig=r.p<0.05;axF.plot([r.lo,r.hi],[yi,yi],color="k",lw=0.8);axF.plot(r.OR,yi,"o",ms=3.5,mfc="k" if sig else "white",mec="k",mew=0.7);axF.text(1.04,yi,"p=%.1e"%r.p,transform=axF.get_yaxis_transform(),fontsize=6,va="center")
axF.set_yticks(y);axF.set_yticklabels([]);axF.set_ylim(axE.get_ylim());axF.set_xlabel("Odds ratio (95% CI)",fontsize=7);axF.tick_params(labelsize=7,length=2);[axF.spines[s].set_visible(False) for s in ("top","right")];axF.set_title("Enrichment",fontsize=7)
fig.text(0.40,0.97,"E",fontsize=10,fontweight="bold");fig.text(0.70,0.97,"F",fontsize=10,fontweight="bold")
fig.savefig(FG+"fig3v17_stage1_AEF.png",dpi=300,bbox_inches="tight");fig.savefig(FG+"fig3v17_stage1_AEF.pdf",bbox_inches="tight");print("saved")
