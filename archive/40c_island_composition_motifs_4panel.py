# 21 (dose + permutation + tiers; builds on 19): first-pass per-locus test of expanded (outlier) alleles on flank methylation.
# Primary: allele-level WLS (homozygotes included), outlier vs non-outlier haplotypes within locus, covariates age, sex, ancestry group; person-cluster robust SE, t with df = outlier-carrier persons - 1.
# Secondary: heterozygous carriers (one outlier, one non-outlier haplotype): within-person difference. Replication: persons split in halves (seed 11); per-locus, no pooling.
import os,sys,time; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT,THRESH
import numpy as np,pandas as pd; from scipy import stats
KMIN=int(os.environ.get("KMIN","5")); H=os.path.expanduser("~"); P=IN+"trgt_parsed/"; A=H+"/cohort_v2/arrays/"; AR=H+"/cohort_v2/arrays_roi/"; HL=H+"/cohort_v2/arrays_hp_len/"; GAP=3; MINR=3; MINC=5; t0=time.time()
pers=[int(l.strip()) for l in open(H+"/trgt_parsed/persons.txt")]; spers=[l.strip() for l in open(A+"persons.txt")]; si={p:i for i,p in enumerate(spers)}; sel=np.array([si[str(p)] for p in pers]); npers=len(pers)
cov=pd.read_csv(OUT+"fig1/person_covariates.csv"); assert list(cov.person)==pers
age=cov.age.values.astype(float); age=(age-np.nanmean(age))/np.nanstd(age); male=cov.male.values.astype(float); D=pd.get_dummies(cov.anc.astype(str),drop_first=True).values.astype(float); Xp=np.column_stack([age,male,D]); okp=np.isfinite(Xp).all(1)
half=np.random.default_rng(11).random(npers)<0.5
ld=lambda f: np.load(f,mmap_mode="r")[sel]
l1=ld(HL+"l1.npy"); l2=ld(HL+"l2.npy"); n1=ld(A+"n1.npy"); n2=ld(A+"n2.npy"); m1=ld(AR+"fm1.npy"); m2=ld(AR+"fm2.npy"); c1=ld(AR+"fc1.npy"); c2=ld(AR+"fc2.npy"); print("loaded",round(time.time()-t0),flush=True)
Lg=np.load(P+"long_len_loci_major.npy",mmap_mode="r"); Sh=np.load(P+"short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]; mot=[b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0] for b in bed]; mlen=np.array([len(m) for m in mot])
el=pd.read_csv(OUT+"fig1/outlier_methylation_eligibility.csv"); el=el[el.k_meth>=KMIN]; print("eligible loci",len(el),flush=True)
def fit(y,out,w,pp,Xc):
    X=np.column_stack([np.ones(len(y)),out,Xc]); X=X[:,np.r_[True,True,X[:,2:].std(0)>0]]; K=X.shape[1]
    if out.std()==0 or len(y)<=K+2: return np.nan,np.nan,0
    XtWX=X.T@(X*w[:,None]); br=np.linalg.pinv(XtWX); beta=br@(X.T@(w*y)); e=y-X@beta; sc=X*(w*e)[:,None]
    u,inv=np.unique(pp,return_inverse=True); G=len(u); Sg=np.zeros((G,K)); np.add.at(Sg,inv,sc); V=br@(Sg.T@Sg)@br*G/(G-1)*(len(y)-1)/(len(y)-K)
    return beta[1],np.sqrt(V[1,1]),G

from statsmodels.stats.multitest import multipletests
FLOOR=float(os.environ.get("FLOOR","0.01")); BMAX=10000; HETFRAC=float(os.environ.get('HETFRAC','0.25')); rngp=np.random.default_rng(21)
def fit2(y,E,w,pp,Xc):
    X=np.column_stack([np.ones(len(y)),E,Xc]); X=X[:,np.r_[True,True,True,X[:,3:].std(0)>0]]; K=X.shape[1]
    XtWX=X.T@(X*w[:,None]); br=np.linalg.pinv(XtWX); beta=br@(X.T@(w*y)); e=y-X@beta; sc=X*(w*e)[:,None]
    u,inv=np.unique(pp,return_inverse=True); G=len(u); Sg=np.zeros((G,K)); np.add.at(Sg,inv,sc); V=br@(Sg.T@Sg)@br*G/(G-1)*(len(y)-1)/(len(y)-K)
    return beta[1:3],V[1:3,1:3]
def perm_p(w,yr,out2,dose2):
    sw=w.sum(); r=yr-(w@yr)/sw
    def stat(e1,e2):
        m1=w@e1/sw; m2=w@e2/sw; c1=e1-m1; c2=e2-m2; S11=w@(c1*c1); S12=w@(c1*c2); S22=w@(c2*c2); t1=w@(c1*r); t2=w@(c2*r); det=S11*S22-S12**2
        if S11<=1e-12: return 0.0
        if det<=1e-9*S11*max(S22,1e-12): return t1*t1/S11
        return ((S22*t1-S12*t2)*t1+(S11*t2-S12*t1)*t2)/det
    s0=stat(out2.ravel(),dose2.ravel()); n=out2.shape[0]; ex=0; b=0
    while b<BMAX:
        idx=rngp.permutation(n); b+=1
        if stat(out2[idx].ravel(),dose2[idx].ravel())>=s0-1e-15: ex+=1
        if ex>=25 and b>=100: break
    return (ex+1)/(b+1),b

# ---- 23: composed outlier-methylation figure in the style of the ancestry figure (14g). Calls from outlier_methylation_test_v2.csv.
import glob,shutil,datetime
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.gridspec import GridSpec
import matplotlib.ticker as mt
from figlib import *
PUR="#CC79A7"; GRYD="#8C8C8C"; GRYL="#CFCFCF"
R=pd.read_csv(OUT+"fig1/outlier_methylation_test_v2.csv")
ff=glob.glob(OUT+"**/locus_features_by_idx.csv",recursive=True)[0]; F=pd.read_csv(ff).set_index("idx")
R=R.join(F[["island_x","promoter_x","msize"]],on="idx")
R["isl"]=R.island_x.fillna(False).astype(bool); R["pro"]=R.promoter_x.fillna(False).astype(bool); R["both"]=R.isl&R.pro
R["msz"]=R.msize.clip(upper=8).astype(int)
sigf=(R.q_joint<0.05)&(R.eff_med.abs()>=0.01)
R["st"]=np.where(R.hit,"hit",np.where(R.class_effect,"class",np.where(sigf,"nohet","ns")))
nq=int((R.q_joint<0.05).sum()); N=[4435,1111,nq,int(sigf.sum()),int(R.hit.sum())]; print("steps",N,"class",int(R.class_effect.sum()))
def arrays(j):
    row=el[el.idx==j].iloc[0]; rr,gr=row.ratio_rule,row.gap_rule
    Lb=np.asarray(Lg[j],float); Sb=np.asarray(Sh[j],float); allb=np.concatenate([Lb,Sb]); allb=allb[np.isfinite(allb)&(allb>0)]
    p90=np.percentile(allb,90); med=np.median(allb); u=np.unique(allb[allb>med]); thr=np.inf
    if rr: thr=min(thr,THRESH*p90)
    if gr and len(u)>=2: v=np.concatenate([[med],u]); i=int(np.diff(v).argmax()); thr=min(thr,u[i])
    T=thr/mlen[j]-1e-9; L=Lb/mlen[j]; S=Sb/mlen[j]; a=np.asarray(l1[:,j],float); b=np.asarray(l2[:,j],float); r1=np.asarray(n1[:,j]); r2=np.asarray(n2[:,j])
    cA=np.asarray(c1[:,j],float); cB=np.asarray(c2[:,j],float); mA=np.asarray(m1[:,j],float); mB=np.asarray(m2[:,j],float)
    okb=(r1>=MINR)&(r2>=MINR)&~np.isnan(a)&~np.isnan(b)&~np.isnan(L)&~np.isnan(S)&(cA>=MINC)&(cB>=MINC)&okp
    gap=L-S; hom=okb&(gap<=0); conf=okb&(gap>GAP); longA=a>b
    mlong=np.where(longA,mA,mB); clong=np.where(longA,cA,cB); mshort=np.where(longA,mB,mA); cshort=np.where(longA,cB,cA)
    ln=np.concatenate([L[hom],L[hom],L[conf],S[conf]]); mc=np.concatenate([mA[hom],mB[hom],mlong[conf],mshort[conf]]); cc=np.concatenate([cA[hom],cB[hom],clong[conf],cshort[conf]])
    g=(cc>0)&np.isfinite(mc)&np.isfinite(ln); ln,mc,cc=ln[g],mc[g],cc[g]; fr=mc/cc
    oL=L[conf]>T; oS=S[conf]>T; car=oL&~oS
    sx=np.column_stack([S[conf][car],L[conf][car]]); sy=np.column_stack([(mshort[conf]/np.maximum(cshort[conf],1))[car],(mlong[conf]/np.maximum(clong[conf],1))[car]])
    return ln,fr,(ln>T),T,sx,sy

def idx_of(ch,ps): return int(R[(R.chrom==ch)&(R.pos==ps)].idx.iloc[0])

# 40: island/promoter (both classes) + most differential motifs (highest / lowest OR) per class. Outlier |eff|>=0.05, graded dose |eff|>=0.025, each vs its tested loci.
import glob, pandas as pd, numpy as np, matplotlib.ticker as mt
from scipy.stats import fisher_exact
from matplotlib.patches import Patch
V=pd.read_csv(OUT+"fig1/outlier_methylation_test_v2.csv"); AC=pd.read_csv(OUT+"fig1/ancestry_replicated_class.csv"); Mt=pd.read_csv(glob.glob(OUT+"**/allele_anc_meta_v2.csv",recursive=True)[0])
Fe=pd.read_csv(glob.glob(OUT+"**/locus_features_by_idx.csv",recursive=True)[0]).set_index("idx")
Fe["isl"]=Fe.island_x.fillna(False).astype(bool); Fe["pro"]=Fe.promoter_x.fillna(False).astype(bool); Fe["both"]=Fe.isl&Fe.pro
comp=str.maketrans("ACGT","TGCA")
def canon(m):
    m=str(m).upper(); rc=m.translate(comp)[::-1]; c=[]
    for s in (m,rc): c+=[s[i:]+s[:i] for i in range(len(s))]
    return min(c)
Fe["can"]=Fe.motif.map(canon); Fe["noAT"]=~Fe.motif.astype(str).str.upper().str.contains("A|T"); Fe["hasAT"]=~Fe.noAT
sets={"Outlier class":(V[V.k_out>=5].idx.values,set(V[(V.hit==True)&(V.eff_med.abs()>=0.05)].idx),"#0072B2"),"Graded dose class":(Mt.idx.values,set(AC[(AC.cls=="graded")&(AC.eff_m.abs()>=0.025)].idx),"#E69F00")}
def stat(x,h):
    a=(x&h).sum(); b=h.sum()-a; c=(x&~h).sum(); d=(~h).sum()-c; _,p=fisher_exact([[a,b],[c,d]]); a2,b2,c2,d2=a+.5,b+.5,c+.5,d+.5; OR=a2*d2/(b2*c2); se=np.sqrt(1/a2+1/b2+1/c2+1/d2)
    return dict(n_hit=int(a),N_hit=int(h.sum()),n_test=int(a+c),pct_hit=100*a/h.sum(),n_rest=int(c),N_rest=int((~h).sum()),pct_rest=100*c/(~h).sum(),OR=OR,lo=np.exp(np.log(OR)-1.96*se),hi=np.exp(np.log(OR)+1.96*se),p=p)
GR1=[("isl","CpG island"),("pro","Promoter"),("both","Promoter + island"),("noAT","GC-only motif (no A/T)"),("hasAT","Motif with A or T")]
rows=[]; MOT={}
for nm,(tested,hits,col) in sets.items():
    h=np.isin(tested,list(hits)); d=Fe.loc[tested]
    for key,l in GR1: rows.append(dict(set=nm,group="island",feature=l,**stat(d[key].values.astype(bool),h)))
    allm=[]
    for m,n in d.can.value_counts().items():
        if n<10 or len(m)>12: continue
        allm.append(dict(set=nm,group="motif",feature=m,**stat((d.can.values==m),h)))
    A=pd.DataFrame(allm); ratio=len(tested)/h.sum()
    hi=A[A.n_hit>=2].sort_values("OR",ascending=False).head(5); lo=A[(A.n_test>=ratio)&~A.feature.isin(hi.feature)].sort_values("OR").head(5)
    sel=pd.concat([hi,lo.iloc[::-1]]); MOT[nm]=list(sel.feature); rows+=sel.to_dict("records")
T=pd.DataFrame(rows); T.to_csv(OUT+"fig1/hits_vs_tested_island_composition_differential_motifs_floor05_025.csv",index=False)
print(T[T.group=="motif"][["set","feature","n_hit","n_test","pct_hit","pct_rest","OR","lo","hi","p"]].round(3).to_string(index=False))
T.to_csv(OUT+"fig1/hits_vs_tested_island_composition_motifs_floor05_025.csv",index=False)
fig=plt.figure(figsize=(7.2,9.8)); gs=fig.add_gridspec(4,2,height_ratios=[3,2.2,7,10],width_ratios=[1.1,1],left=0.17,right=0.97,top=0.96,bottom=0.07,hspace=0.4,wspace=0.1); w=0.19
def panel(r,names,subsets,title,group):
    y=np.arange(len(names))[::-1]; a=fig.add_subplot(gs[r,0]); b=fig.add_subplot(gs[r,1]); nsub=len(subsets)
    for si,(nm,col) in enumerate(subsets):
        d=T[(T.set==nm)&(T.group==group)].set_index("feature").loc[names]; off=(si-(nsub-1)/2)*(0.42 if nsub>1 else 0)
        a.barh(y+off+w/2,d.pct_rest,height=w,color="#bdbdbd",lw=0); a.barh(y+off-w/2,d.pct_hit,height=w,color=col,lw=0)
        o2=((nsub-1)/2-si)*(0.3 if nsub>1 else 0); b.errorbar(d.OR,y+o2,xerr=[d.OR-d.lo,d.hi-d.OR],fmt="o",ms=3.5,color=col,elinewidth=0.9)
    a.set_yticks(y); a.set_yticklabels(names,fontsize=7); a.set_xlabel("Loci (%)",fontsize=7); a.set_title(title,fontsize=8,fontweight="bold",loc="left")
    b.axvline(1,color="#555555",lw=0.7,ls=":"); b.set_xscale("log"); b.xaxis.set_major_formatter(mt.ScalarFormatter()); b.xaxis.set_minor_formatter(mt.NullFormatter()); b.set_xticks([0.1,1,10]); b.set_yticks(y); b.set_yticklabels([]); b.set_xlabel("Odds ratio (95% CI)",fontsize=7)
    for q in (a,b):
        q.set_ylim(-0.6,len(names)-0.4); q.tick_params(length=2,labelsize=7)
        for s in ["top","right"]: q.spines[s].set_visible(False)
    a.text(-0.42,1.2,"ABCD"[r],transform=a.transAxes,fontsize=10,fontweight="bold",va="top")
panel(0,[l for _,l in GR1[:3]],[(k,v[2]) for k,v in sets.items()],"CpG island and promoter","island")
panel(1,[l for _,l in GR1[3:]],[(k,v[2]) for k,v in sets.items()],"Motif composition","island")
for r,(nm,(t_,h_,col)) in enumerate(sets.items(),start=2):
    panel(r,MOT[nm],[(nm,col)],"%s: most differential motifs (highest to lowest OR)"%nm,"motif")
n1=T[T.set=="Outlier class"].iloc[0]; n2=T[T.set=="Graded dose class"].iloc[0]
fig.legend(handles=[Patch(color="#bdbdbd",label="Other tested loci"),Patch(color="#0072B2",label="Outlier-class hits, |effect| >= 0.05 (n=%d of %d)"%(n1.N_hit,n1.N_hit+n1.N_rest)),Patch(color="#E69F00",label="Graded-dose loci, |effect| >= 0.025 (n=%d of %d)"%(n2.N_hit,n2.N_hit+n2.N_rest))],loc="lower center",ncol=3,fontsize=6.5,frameon=False,bbox_to_anchor=(0.55,0.0)); plt.rcParams["pdf.fonttype"]=42
fig.savefig(OUT+"figs/fig6d_island_composition_motifs_4panel.png",dpi=300); fig.savefig(OUT+"figs/fig6d_island_composition_motifs_4panel.pdf"); print("saved")
