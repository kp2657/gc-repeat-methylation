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
    dose=np.where(out>0,np.log2(np.maximum(ln,1e-9)/T),0.0); Xc=Xp[pp]; npo=int(np.unique(pp[out>0]).size)
    r=dict(idx=int(j),chrom=bed[j][0],pos=int(bed[j][1]),motif=mot[j],n_alleles=len(ln),k_out=k,n_out_persons=npo,base_meth=float(np.average(fr[out==0],weights=cc[out==0])),out_meth=float(np.average(fr[out>0],weights=cc[out>0])))
    bb,ss,_=fit(fr,out,cc,pp,Xc); r["beta_bin"]=bb; r["p_bin"]=float(2*stats.t.sf(abs(bb/ss),max(1,npo-1))) if ss>0 else np.nan
    for h,mk in ((1,half[pp]),(2,~half[pp])):
        ko=int(out[mk].sum()); bh,sh,_=fit(fr[mk],out[mk],cc[mk],pp[mk],Xc[mk]) if ko>=2 else (np.nan,np.nan,0); r["k_h%d"%h]=ko; r["beta_h%d"%h]=bh; r["z_h%d"%h]=bh/sh if (sh and sh>0) else np.nan
    E=np.column_stack([out,dose]); bq,Vq=fit2(fr,E,cc,pp,Xc); r["beta_out"],r["beta_dose"]=float(bq[0]),float(bq[1]); dmed=float(np.median(dose[out>0])); r["dose_med"]=dmed; r["eff_med"]=float(bq[0]+bq[1]*dmed)
    try: Wd=float(bq@np.linalg.pinv(Vq)@bq); r["p_wald"]=float(stats.chi2.sf(Wd,2))
    except Exception: r["p_wald"]=np.nan
    Xo=np.column_stack([np.ones(len(fr)),Xc]); sq=np.sqrt(cc); cf=np.linalg.lstsq(Xo*sq[:,None],fr*sq,rcond=None)[0]; yr=fr-Xo@cf
    od=np.argsort(pp,kind="stable"); cnt=np.bincount(pp[od]); cnt=cnt[cnt>0]
    if (cnt==2).all(): r["p_perm"],r["n_perm"]=perm_p(cc[od].astype(float),yr[od],out[od].reshape(-1,2),dose[od].reshape(-1,2))
    else: r["p_perm"],r["n_perm"]=np.nan,0
    oL=L[conf]>T; oS=S[conf]>T; car=oL&~oS; dm=(mlong[conf]/np.maximum(clong[conf],1)-mshort[conf]/np.maximum(cshort[conf],1))[car]; dl=np.log2(np.maximum(L[conf][car],1e-9)/T); r["het_n"]=int(car.sum())
    if len(dm)>=3: r["het_mean"]=float(dm.mean()); r["het_p"]=float(stats.ttest_1samp(dm,0).pvalue)
    else: r["het_mean"]=r["het_p"]=np.nan
    r["het_slope"]=r["het_slope_p"]=np.nan
    if len(dm)>=5 and dl.std()>0: lr=stats.linregress(dl,dm); r["het_slope"]=float(lr.slope); r["het_slope_p"]=float(lr.pvalue)
    rows.append(r)
    if (n_+1)%100==0: print(n_+1,len(el),round(time.time()-t0),flush=True)
R=pd.DataFrame(rows); ok=R.p_perm.notna(); R["q_joint"]=np.nan; R.loc[ok,"q_joint"]=multipletests(R.p_perm[ok],method="fdr_bh")[1]
okh=R.het_p.notna()&(R.het_n>=5); R["q_het"]=np.nan; R.loc[okh,"q_het"]=multipletests(R.het_p[okh],method="fdr_bh")[1]
sg=np.sign(R.eff_med); R["het_same_sign"]=np.sign(R.het_mean)==sg; R["rep_same_sign"]=(np.sign(R.beta_h1)==sg)&(np.sign(R.beta_h2)==sg)
sig=(R.q_joint<0.05)&(R.eff_med.abs()>=FLOOR)&R.rep_same_sign
hetok=R.het_mean.notna()&(np.sign(R.het_mean)==sg)&(R.het_mean.abs()>=HETFRAC*R.eff_med.abs())
R["hit"]=sig&hetok; R["class_effect"]=sig&R.het_mean.notna()&~hetok; R["no_het"]=sig&R.het_mean.isna()
t1=R.hit; t2=pd.Series(False,index=R.index)
R["tier"]=R.hit.astype(int); R.to_csv(OUT+"fig1/outlier_methylation_test_v2.csv",index=False)
print("rows",len(R),"perm tested",int(ok.sum()),"| floor",FLOOR)
print("joint FDR5 & floor:",int(((R.q_joint<0.05)&(R.eff_med.abs()>=FLOOR)).sum()),"| tier1",int(t1.sum()),"pos",int((R.eff_med[t1]>0).sum()),"| tier2",int(t2.sum()),"pos",int((R.eff_med[t2]>0).sum()))
print("het-discordant among joint-significant:",int(((R.q_joint<0.05)&(R.eff_med.abs()>=FLOOR)&~R.het_same_sign&R.het_mean.notna()).sum()),"| no het (n<3):",int(((R.q_joint<0.05)&(R.eff_med.abs()>=FLOOR)&R.het_mean.isna()).sum()))
Rk=R.set_index("idx"); names={1409:"AFF3",10318:"LINGO3",6315:"FRA10AC1",7365:"DIP2B",11168:"PCMTD2",6922:"C11orf80",3658:"FAM193B",6547:"DPYSL4",603:"ABCD3",10442:"GIPC1",3768:"TBC1D7"}
for j,nm in names.items():
    if j in Rk.index: q=Rk.loc[j]; print("%-9s k%-4d eff_med %+.2f  q_joint %.3g  het %s q_het %s tier %d"%(nm,q.k_out,q.eff_med,q.q_joint,("%+.2f"%q.het_mean) if q.het_mean==q.het_mean else "na",("%.2g"%q.q_het) if q.q_het==q.q_het else "na",q.tier))
for ch,ps in (("chr20",8540592),("chr6",20168799),("chr14",93106154),("chr7",124451525),("chr22",20299686)):
    q=R[(R.chrom==ch)&(R.pos==ps)]
    if len(q): q=q.iloc[0]; print("%s:%d k%d eff_med %+.2f q_joint %.3g het %+.2f tier %d"%(ch,ps,q.k_out,q.eff_med,q.q_joint,q.het_mean,q.tier))
print("single test: hit",int(R.hit.sum()),"pos",int((R.eff_med[R.hit]>0).sum()),"| class_effect",int(R.class_effect.sum()),"| no_het",int(R.no_het.sum()),"| perm at cap",int((R.n_perm>=BMAX).sum()))
print("done",round(time.time()-t0))
