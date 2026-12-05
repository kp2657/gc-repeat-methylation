# 19: first-pass per-locus test of expanded (outlier) alleles on flank methylation.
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
rows=[]
for n_,(j,rr,gr) in enumerate(zip(el.idx.values,el.ratio_rule.values,el.gap_rule.values)):
    Lb=np.asarray(Lg[j],float); Sb=np.asarray(Sh[j],float); allb=np.concatenate([Lb,Sb]); allb=allb[np.isfinite(allb)&(allb>0)]
    p90=np.percentile(allb,90); med=np.median(allb); u=np.unique(allb[allb>med]); thr=np.inf
    if rr: thr=min(thr,THRESH*p90)
    if gr and len(u)>=2: v=np.concatenate([[med],u]); i=int(np.diff(v).argmax()); thr=min(thr,u[i])
    T=thr/mlen[j]-1e-9; L=Lb/mlen[j]; S=Sb/mlen[j]; a=np.asarray(l1[:,j],float); b=np.asarray(l2[:,j],float); r1=np.asarray(n1[:,j]); r2=np.asarray(n2[:,j])
    cA=np.asarray(c1[:,j],float); cB=np.asarray(c2[:,j],float); mA=np.asarray(m1[:,j],float); mB=np.asarray(m2[:,j],float)
    okb=(r1>=MINR)&(r2>=MINR)&~np.isnan(a)&~np.isnan(b)&~np.isnan(L)&~np.isnan(S)&(cA>=MINC)&(cB>=MINC)&okp
    gap=L-S; hom=okb&(gap<=0); conf=okb&(gap>GAP); longA=a>b; pid=np.arange(npers)
    mlong=np.where(longA,mA,mB); clong=np.where(longA,cA,cB); mshort=np.where(longA,mB,mA); cshort=np.where(longA,cB,cA)
    ln=np.concatenate([L[hom],L[hom],L[conf],S[conf]]); mc=np.concatenate([mA[hom],mB[hom],mlong[conf],mshort[conf]]); cc=np.concatenate([cA[hom],cB[hom],clong[conf],cshort[conf]]); pp=np.concatenate([pid[hom],pid[hom],pid[conf],pid[conf]])
    g=(cc>0)&np.isfinite(mc)&np.isfinite(ln); ln,mc,cc,pp=ln[g],mc[g],cc[g],pp[g]; fr=mc/cc; out=(ln>T).astype(float); k=int(out.sum())
    if k<KMIN: continue
    Xc=Xp[pp]; b0,s0,G0=fit(fr,out,cc,pp,Xc); npo=int(np.unique(pp[out>0]).size); dfm=max(1,npo-1)
    r=dict(idx=int(j),chrom=bed[j][0],pos=int(bed[j][1]),motif=mot[j],n_alleles=len(ln),k_out=k,n_out_persons=npo,base_meth=float(np.average(fr[out==0],weights=cc[out==0])),out_meth=float(np.average(fr[out>0],weights=cc[out>0])),beta=b0,se=s0,t=b0/s0 if s0>0 else np.nan)
    r["p"]=float(2*stats.t.sf(abs(r["t"]),dfm)) if np.isfinite(r["t"]) else np.nan
    for h,mk in ((1,half[pp]),(2,~half[pp])):
        ko=int(out[mk].sum()); bh,sh,_=fit(fr[mk],out[mk],cc[mk],pp[mk],Xc[mk]) if ko>=2 else (np.nan,np.nan,0); r["k_h%d"%h]=ko; r["beta_h%d"%h]=bh; r["z_h%d"%h]=bh/sh if (sh and sh>0) else np.nan
    oL=L[conf]>T; oS=S[conf]>T; car=oL&~oS; dm=(mlong[conf]/np.maximum(clong[conf],1)-mshort[conf]/np.maximum(cshort[conf],1))[car]; r["het_n"]=int(car.sum()); r["het_both_out"]=int((oL&oS).sum())
    if len(dm)>=3: r["het_mean"]=float(dm.mean()); r["het_se"]=float(dm.std(ddof=1)/np.sqrt(len(dm))); r["het_p"]=float(stats.ttest_1samp(dm,0).pvalue)
    else: r["het_mean"]=r["het_se"]=r["het_p"]=np.nan
    rows.append(r)
    if (n_+1)%200==0: print(n_+1,len(el),round(time.time()-t0),flush=True)
R=pd.DataFrame(rows); ok=R.p.notna(); from statsmodels.stats.multitest import multipletests
R["q"]=np.nan; R.loc[ok,"q"]=multipletests(R.p[ok],method="fdr_bh")[1]
sg=np.sign(R.beta); R["rep_same_sign"]=(np.sign(R.beta_h1)==sg)&(np.sign(R.beta_h2)==sg); R["rep_each_z"]=R.rep_same_sign&(R.z_h1.abs()>1.645)&(R.z_h2.abs()>1.645); R["het_same_sign"]=np.sign(R.het_mean)==sg
R.to_csv(OUT+"fig1/outlier_methylation_test.csv",index=False); print("rows",len(R),"tested",int(ok.sum()))
for fl in (0,0.05,0.10):
    s=R[(R.q<0.05)&(R.beta.abs()>=fl)]; print("floor",fl,"FDR5 n",len(s),"pos",int((s.beta>0).sum()),"| same sign both halves",int(s.rep_same_sign.sum()),"| each half |z|>1.645",int(s.rep_each_z.sum()),"| het same sign",int(s.het_same_sign.sum()),"of het_n>=3",int(s.het_mean.notna().sum()))
print(R[(R.q<0.05)&(R.beta.abs()>=0.10)].sort_values("beta",key=abs,ascending=False)[["chrom","pos","motif","k_out","beta","q","rep_each_z","het_n","het_mean"]].head(15).to_string())
print("done",round(time.time()-t0))
