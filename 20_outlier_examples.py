# 20 (examples; reuses 19 loading/fit): first-pass per-locus test of expanded (outlier) alleles on flank methylation.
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

import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; from figlib import *
R=pd.read_csv(OUT+"fig1/outlier_methylation_test.csv"); E=el.set_index("idx"); key={(r.chrom,r.pos):r.idx for r in R.itertuples()}; key[('chr10',132186856)]=6547
def get(j):
    rr=E.loc[j,"ratio_rule"]; gr=E.loc[j,"gap_rule"]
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
    g=(cc>0)&np.isfinite(mc)&np.isfinite(ln); return ln[g],(mc/cc)[g],T
groups=[("Called; within-person effect agrees",[("AFF3","chr2",100104798),("LINGO3","chr19",2308142),("PRODHLP","chr22",20299686),("DIP2B","chr12",50505001)]),
 ("Caution: allele-level effect, no within-person effect",[("","chr20",8540592),("","chr6",20168799),("","chr14",93106154),("","chr7",124451525)]),
 ("Not called by the first-pass filters",[("DPYSL4 (below 0.10 floor)","chr10",132186856),("C11orf80 (q 0.13)","chr11",66744819),("FAM193B (q 0.27)","chr5",177554489),("PCMTD2 (q 0.10)","chr20",64255723)])]
fig,axs=plt.subplots(3,4,figsize=(7.6,6.6),sharey=True); rng=np.random.default_rng(3)
for r_,(gt,loci) in enumerate(groups):
    for c_,(nm,ch,ps) in enumerate(loci):
        ax=axs[r_,c_]; j=key.get((ch,ps)); 
        if j is None: ax.axis("off"); print("missing",ch,ps); continue
        ln,fr,T=get(j); q=R[R.idx==j].iloc[0]; o=ln>T; ni=np.where(~o)[0]; ni=rng.choice(ni,min(1500,len(ni)),replace=False)
        ax.scatter(ln[ni],fr[ni],s=2,color="#999999",alpha=0.25,lw=0,rasterized=True); ax.scatter(ln[o],fr[o],s=4,color="#0072B2",alpha=0.6,lw=0,rasterized=True)
        ax.axvline(T,color="#555555",lw=0.6,ls="--"); ax.plot([ln.min(),T],[q.base_meth]*2,color="#333333",lw=1.0); ax.plot([T,ln.max()],[q.out_meth]*2,color="#0072B2",lw=1.4)
        lab=nm if nm else "chr%s:%.2f Mb %s"%(ch[3:],ps/1e6,q.motif); het=("%+.2f"%q.het_mean) if q.het_mean==q.het_mean else "na"
        ax.set_title(lab+chr(10)+"k %d, allele %+.2f, het %s"%(q.k_out,q.beta,het),loc="left",fontsize=7); ax.set_ylim(0,1)
        for s_ in ("top","right"): ax.spines[s_].set_visible(False)
        if c_==0: ax.set_ylabel("Flank methylation")
        if r_==2: ax.set_xlabel("Repeat length (units)")
for r_,(gt,_) in enumerate(groups): fig.text(0.01,0.985-r_*0.325,"ABC"[r_]+"   "+gt,fontsize=8,fontweight="bold",va="top")
fig.subplots_adjust(left=0.07,right=0.99,top=0.90,bottom=0.07,hspace=0.75,wspace=0.12)
for e,kw in (("png",dict(dpi=300)),("pdf",{})): fig.savefig(OUT+"figs/figS_outlier_methylation_examples."+e,**kw)
print("done")
