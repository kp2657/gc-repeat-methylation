import sys,os;sys.path.insert(0,os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"));import fontguard
import numpy as np,pandas as pd,glob,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from scipy.stats import beta as Bt
D=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(D);sys.path.insert(0,D)
from config import OUT
F=OUT+"figs/";CA=OUT+"cpg_all/"
HIT,GREY,BLUE="#D55E00","#B3B3B3","#0072B2"
FIN=set(pd.read_csv(CA+"fig3_final_hits_INTERNAL.csv").idx)
v=pd.read_csv(OUT+"fig1/variable_repeat_flags.csv");var=set(v.bed_idx[v.variable.astype(bool)])
oc=pd.read_csv(OUT+"fig1/outlier_calls_v4.csv");LO=set(oc.idx[oc.outlier.astype(bool)])&var
en=pd.read_csv(CA+"enrich141nd5k_all_INTERNAL.csv");ef=pd.concat([pd.read_csv(f) for f in glob.glob(CA+"effect141_s*_INTERNAL.csv")])
# panel C volcano
m=en.merge(ef[["idx","lfc"]],on="idx")
fig,a=plt.subplots(figsize=(2.5,2.4))
fl=1/(m.B.values+1);atf=m.pperm.values<=fl*1.0001;sid=1-(1-np.clip(m.pobs.values,0,1))**4
pc=np.where(atf,np.minimum(sid,fl),m.pperm.values);y=np.minimum(-np.log10(np.clip(pc,1e-300,1)),40);h=m.idx.isin(FIN).values;pthr=pc[h].max();ncap=int((y>=40).sum())
a.scatter(m.lfc[~h],y[~h],s=1.5,color=GREY,lw=0,rasterized=True);a.scatter(m.lfc[h],y[h],s=3,color=HIT,lw=0)
a.axhline(-np.log10(pthr),color="k",lw=0.4,ls="--");a.set_xlabel("Log fold enrichment of calls in length tail",fontsize=7);a.set_ylabel("-log10 P (analytic where permutation at floor)",fontsize=7)
a.set_title(("%d of %d repeat-supported loci (BH q<0.05, PIP>0.95)"+chr(10)+"(%d plotted at the y cap of 40)")%(h.sum(),len(m),ncap),fontsize=7,color=HIT,loc="left")
a.tick_params(labelsize=7);[s.set_visible(False) for s in (a.spines["top"],a.spines["right"])]
fig.tight_layout();fig.savefig(F+"fig3v13_C.png",dpi=300);plt.close(fig)
# panel D forest
def ci_or(a_,b_,c_,d_):
    a_,b_,c_,d_=[x+.5 for x in (a_,b_,c_,d_)];o=a_*d_/(b_*c_);se=np.sqrt(1/a_+1/b_+1/c_+1/d_);return o,o*np.exp(-1.96*se),o*np.exp(1.96*se)
rows=[]
e2=en[en.idx.isin(var)];f=set(e2.idx[e2.idx.isin(FIN)]);u=set(e2.idx)
rows.append(("Locus level",)+ci_or(len(f&LO),len(f-LO),len((u-f)&LO),len((u-f)-LO)))
h1=pd.read_csv(CA+"hapoverlap141nd_INTERNAL.csv");h1=h1[h1.idx.isin(var)&h1.idx.isin(FIN)]
for nm,lab in (("any","All"),("up","Hyper"),("dn","Hypo")):
    a_,b_,c_,d_=[h1[nm+"_"+x].values.astype(float) for x in "abcd"];n_=a_+b_+c_+d_;ok=(n_>0)&((a_+b_)>0)&((a_+c_)>0);a_,b_,c_,d_,n_=a_[ok],b_[ok],c_[ok],d_[ok],n_[ok]
    R=a_*d_/n_;S=b_*c_/n_;o=R.sum()/S.sum();P=(a_+d_)/n_;Q=(b_+c_)/n_
    vr=(P*R).sum()/(2*R.sum()**2)+(P*S+Q*R).sum()/(2*R.sum()*S.sum())+(Q*S).sum()/(2*S.sum()**2);se=np.sqrt(vr)
    rows.append(("Allele level, %s"%lab,o,o*np.exp(-1.96*se),o*np.exp(1.96*se)))
h2=pd.read_csv(CA+"hapdisc141nd_INTERNAL.csv");h2=h2[h2.idx.isin(var)&h2.idx.isin(FIN)]
for nm,lab in (("any","All"),("up","Hyper"),("dn","Hypo")):
    n_=int(h2[nm+"_pairs"].sum());k=int(h2[nm+"_pairs_lo"].sum());od=lambda p:p/(1-p)
    rows.append(("Within person, %s"%lab,od(k/n_),od(Bt.ppf(.025,k,n_-k+1)),od(Bt.ppf(.975,k+1,n_-k))))
fig,a=plt.subplots(figsize=(3.4,2.4));
for i,(lab,o,lo,hi) in enumerate(rows):
    col=GREY if i==0 else (BLUE if lab.startswith("Allele") else HIT)
    a.plot([lo,hi],[-i,-i],color=col,lw=1);a.scatter([o],[-i],s=12,color=col,zorder=3)
    a.text(4.5,-i,"%.2f (%.2f-%.2f)"%(o,lo,hi),va="center",fontsize=7)
a.set_xscale("log");a.minorticks_off();a.set_xlim(0.5,4.2);a.set_xticks([0.5,1,2,4]);a.set_xticklabels(["0.5","1","2","4"]);a.axvline(1,color="k",lw=0.4)
a.set_yticks([-i for i in range(len(rows))]);a.set_yticklabels([r[0] for r in rows],fontsize=7);a.tick_params(axis="x",labelsize=7)
a.set_xlabel("Odds that methylation-outlier haplotype is the length outlier",fontsize=7);[s.set_visible(False) for s in (a.spines["top"],a.spines["right"])]
fig.subplots_adjust(left=0.30,right=0.68,bottom=0.2,top=0.97);fig.savefig(F+"fig3v13_D.png",dpi=300);plt.close(fig)
for r in rows: print(r[0],round(r[1],2),round(r[2],2),round(r[3],2))
