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

# 35: allele-level methylation vs repeat length. Figure 2 = outlier-test hits (top 12 by effect), Figure 3 = graded length-dose loci (ancestry-replicated, class graded; 6 positive + 6 negative by effect).
import matplotlib.ticker as mt, pandas as pd
V=pd.read_csv(OUT+"fig1/outlier_methylation_test_v2.csv"); CS=pd.read_csv(OUT+"fig1/changepoint_scan_all_loci.csv")[["idx","T","gn"]]
AC=pd.read_csv(OUT+"fig1/ancestry_replicated_class.csv")
GN=dict(zip(CS.idx,CS.gn))
H1=V[(V.hit==True)&(V.eff_med>0)].merge(CS[["idx","T"]],on="idx").sort_values("eff_med",ascending=False).head(12).reset_index(drop=True)
G=AC[AC.cls=="graded"]; H2=pd.concat([G[G.eff_m>0].assign(a=lambda d:d.eff_m).sort_values("a",ascending=False).head(6),G[G.eff_m<0].assign(a=lambda d:-d.eff_m).sort_values("a",ascending=False).head(6)]).reset_index(drop=True)

def arrays_any(j):
    Lb=np.asarray(Lg[j],float); Sb=np.asarray(Sh[j],float)
    L=Lb/mlen[j]; S=Sb/mlen[j]; a=np.asarray(l1[:,j],float); b=np.asarray(l2[:,j],float); r1=np.asarray(n1[:,j]); r2=np.asarray(n2[:,j])
    cA=np.asarray(c1[:,j],float); cB=np.asarray(c2[:,j],float); mA=np.asarray(m1[:,j],float); mB=np.asarray(m2[:,j],float)
    okb=(r1>=MINR)&(r2>=MINR)&~np.isnan(a)&~np.isnan(b)&~np.isnan(L)&~np.isnan(S)&(cA>=MINC)&(cB>=MINC)&okp
    gap=L-S; hom=okb&(gap<=0); conf=okb&(gap>GAP); longA=a>b
    mlong=np.where(longA,mA,mB); clong=np.where(longA,cA,cB); mshort=np.where(longA,mB,mA); cshort=np.where(longA,cB,cA)
    ln=np.concatenate([L[hom],L[hom],L[conf],S[conf]]); mc=np.concatenate([mA[hom],mB[hom],mlong[conf],mshort[conf]]); cc=np.concatenate([cA[hom],cB[hom],clong[conf],cshort[conf]])
    g=(cc>0)&np.isfinite(mc)&np.isfinite(ln); ln,mc,cc=ln[g],mc[g],cc[g]
    return ln,mc/cc,None,None,None,None

GREY="#9a9a9a"; PINK="#CC79A7"; DK="#222222"
def label(j,chrom,pos,motif):
    g=GN.get(j); g=g if isinstance(g,str) else "%s:%.2f Mb"%(chrom,pos/1e6); m=str(motif); m=m if len(m)<=8 else m[:7]+"…"
    return "%s %s"%(g,m)
def grid(H,fn,mode):
    fig,axs=plt.subplots(4,3,figsize=(7.2,8.6)); plt.subplots_adjust(left=0.09,right=0.98,top=0.96,bottom=0.07,hspace=0.55,wspace=0.32)
    for a,(_,r) in zip(axs.ravel(),H.iterrows()):
        j=int(r.idx); ln,fr,_,_,_,_=(arrays(j) if mode=='out' else arrays_any(j)); ln=np.asarray(ln,float); fr=np.asarray(fr,float)
        if mode=="out":
            hi=ln>=r["T"]; a.scatter(fr[~hi],ln[~hi],s=3,color=GREY,alpha=0.35,lw=0,rasterized=True); a.scatter(fr[hi],ln[hi],s=12,color=PINK,lw=0); a.axhline(r["T"],color=PINK,lw=0.8)
        else:
            a.scatter(fr,ln,s=3,color=GREY,alpha=0.35,lw=0,rasterized=True)
        a.set_yscale("log"); a.yaxis.set_major_formatter(mt.ScalarFormatter()); a.yaxis.set_minor_formatter(mt.NullFormatter()); a.set_xlim(0,1)
        a.set_title(label(j,r.chrom,r.pos,r.motif),fontsize=8,fontweight="bold",loc="left"); a.set_xlabel("Methylation",fontsize=7); a.set_ylabel("Repeat length (units, log)",fontsize=7)
        for s in ["top","right"]: a.spines[s].set_visible(False)
        a.tick_params(length=2,labelsize=7)
    cap="Grey = alleles below the outlier threshold, pink = outlier alleles (line = threshold). Top 12 outlier-test hits by effect." if mode=="out" else "Each dot = one allele. Six loci with the largest positive and six with the largest negative length effect (graded, replicated in at least 2 ancestry groups)."
    fig.text(0.09,0.015,cap,fontsize=6.5,color="#555555"); plt.rcParams["pdf.fonttype"]=42
    fig.savefig(OUT+"figs/"+fn+".png",dpi=300); fig.savefig(OUT+"figs/"+fn+".pdf")
grid(H1,"fig2_outlier_hits_alleles","out"); grid(H2,"fig3_graded_dose_alleles","dose")
print(H1[["idx","eff_med"]].round(2).values.tolist()); print(H2[["idx","eff_m","motif"]].round(3).values.tolist())
