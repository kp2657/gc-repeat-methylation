# 13: allele-level flank methylation vs repeat length WITHIN each predicted-ancestry group (homozygotes included), adjusted for age, sex and 5 within-group ancestry PCs. Replication across groups is done in 13b.
# Unit: haplotype (homozygous persons contribute both haplotypes at L; confident hets (gap>3 units) contribute long and short; ambiguous hets excluded) - same assignment as 07.
# Model per locus x group: weighted least squares of methylation fraction on length (repeat units), weights = CpG calls, person-clustered robust SE.
import os,sys,time,ast,glob; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT
import numpy as np,pandas as pd
H=os.path.expanduser("~"); P=IN+"trgt_parsed/"; A=H+"/cohort_v2/arrays/"; AR=H+"/cohort_v2/arrays_roi/"; HL=H+"/cohort_v2/arrays_hp_len/"; GAP=3; MINR=3; MINC=5; MINN=12; NPC=5; GROUPS=["afr","eur","amr","eas","sas"]
which=os.environ.get("LOCI","sub"); outname=os.environ.get("OUTNAME","allele_anc_sub.csv")
pers=[int(l.strip()) for l in open(H+"/trgt_parsed/persons.txt")]; spers=[l.strip() for l in open(A+"persons.txt")]; si={p:i for i,p in enumerate(spers)}; sel=np.array([si[str(p)] for p in pers]); npers=len(pers)
cov=pd.read_csv(OUT+"fig1/person_covariates.csv"); assert list(cov.person)==pers
anc=pd.read_csv(glob.glob(os.path.expanduser("~/workspace/vwb-aou-datasets-controlled-v9/")+"v9/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv")[0],sep=chr(9)); anc["person"]=anc.research_id.astype(int)
pc=anc.set_index("person").pca_features.map(lambda s: ast.literal_eval(s)[:NPC] if isinstance(s,str) else [np.nan]*NPC); PC=np.array([pc.get(p,[np.nan]*NPC) for p in pers],float)
Cg={}; rowmap={}
for g in GROUPS:
    m=((cov.anc==g)&cov.age.notna()&cov.male.notna()).values&~np.isnan(PC).any(axis=1); ix=np.where(m)[0]; X=np.column_stack([cov.age.values[ix],cov.male.values[ix],PC[ix]]); X=(X-X.mean(0))/X.std(0); Cg[g]=X; r=-np.ones(npers,int); r[ix]=np.arange(len(ix)); rowmap[g]=r
    print(g,"persons with full covariates:",len(ix),flush=True)
ld=lambda f: np.load(f,mmap_mode="r")[sel]
l1=ld(HL+"l1.npy"); l2=ld(HL+"l2.npy"); n1=ld(A+"n1.npy"); n2=ld(A+"n2.npy"); m1=ld(AR+"fm1.npy"); m2=ld(AR+"fm2.npy"); c1=ld(AR+"fc1.npy"); c2=ld(AR+"fc2.npy")
Lg=np.load(P+"long_len_loci_major.npy",mmap_mode="r"); Sh=np.load(P+"short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]; mlen=np.array([len(b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0]) for b in bed])
oc=pd.read_csv(OUT+"fig1/outlier_calls_v4.csv"); idxs=[int(j) for j in oc.idx.values]
if which=="sub":
    t=pd.read_csv(OUT+"fig1/graded_threshold_test.csv"); hit=list(t.idx[t.q_d002<0.05]); rest=[j for j in t.idx if j not in set(hit)]; rng=np.random.default_rng(7); idxs=[int(j) for j in hit]+[int(j) for j in rng.choice(rest,300,replace=False)]
def alleles(j):
    L=np.asarray(Lg[j],float)/mlen[j]; S=np.asarray(Sh[j],float)/mlen[j]; a=np.asarray(l1[:,j],float); b=np.asarray(l2[:,j],float); r1=np.asarray(n1[:,j]); r2=np.asarray(n2[:,j])
    cA=np.asarray(c1[:,j],float); cB=np.asarray(c2[:,j],float); mA=np.asarray(m1[:,j],float); mB=np.asarray(m2[:,j],float)
    okb=(r1>=MINR)&(r2>=MINR)&~np.isnan(a)&~np.isnan(b)&~np.isnan(L)&~np.isnan(S)&(cA>=MINC)&(cB>=MINC)
    gap=L-S; hom=okb&(gap<=0); conf=okb&(gap>GAP); longA=a>=b; pid=np.arange(npers)
    mlong=np.where(longA,mA,mB); clong=np.where(longA,cA,cB); mshort=np.where(longA,mB,mA); cshort=np.where(longA,cB,cA)
    ln=np.concatenate([L[hom],L[hom],L[conf],S[conf]]); mc=np.concatenate([mA[hom],mB[hom],mlong[conf],mshort[conf]]); cc=np.concatenate([cA[hom],cB[hom],clong[conf],cshort[conf]]); pp=np.concatenate([pid[hom],pid[hom],pid[conf],pid[conf]])
    return ln,mc,cc,pp
def fit(ln,fr,w,pp,Xc):
    from scipy.stats import t as tdist
    X=np.column_stack([np.ones(len(ln)),ln-ln.mean(),Xc]); K=X.shape[1]; sw=np.sqrt(w); Xs=X*sw[:,None]; ys=fr*sw
    M=np.linalg.inv(Xs.T@Xs); beta=M@(Xs.T@ys); es=ys-Xs@beta
    u,inv=np.unique(pp,return_inverse=True); G=len(u)
    if G<=K+1: raise ValueError('few clusters')
    cnt=np.bincount(inv); assert cnt.max()<=2
    order=np.argsort(inv,kind='stable'); starts=np.r_[0,np.cumsum(cnt)[:-1]]
    c1=np.where(cnt==1)[0]; c2=np.where(cnt==2)[0]
    m1=M[1]; S=[];Lw=[]
    if len(c1):
        r=order[starts[c1]]; B=Xs[r]; h=np.einsum('ik,kl,il->i',B,M,B); a=1/np.sqrt(np.clip(1-h,1e-8,None)); uu=(B@m1)*a; S.append(uu*es[r]); Lw.append(uu**2)
    if len(c2):
        r1=order[starts[c2]]; r2=order[starts[c2]+1]; B=np.stack([Xs[r1],Xs[r2]],1)
        Hg=np.einsum('gik,kl,gjl->gij',B,M,B); D=np.eye(2)[None]-Hg; lam,V=np.linalg.eigh(D); A=np.einsum('gij,gj,glj->gil',V,1/np.sqrt(np.clip(lam,1e-8,None)),V)
        mm=B@m1; uu=np.einsum('gi,gij->gj',mm,A); e2=np.stack([es[r1],es[r2]],1); S.append((uu*e2).sum(1)); Lw.append((uu**2).sum(1))
    S=np.concatenate(S); Lw=np.concatenate(Lw); se=float(np.sqrt((S**2).sum())); dfs=float((Lw.sum()**2)/(Lw**2).sum()); dfs=max(1.0,min(dfs,G-K))
    return beta[1],se,G,dfs
rows=[]; t0=time.time()
for k,j in enumerate(idxs):
    ln,mc,cc,pp=alleles(j)
    for g in GROUPS:
        r=rowmap[g][pp]; ok=(r>=0)&(cc>0)
        if ok.sum()<MINN: continue
        l=ln[ok]; f=(mc[ok]/cc[ok]); w=cc[ok]; q=pp[ok]; Xc=Cg[g][r[ok]]; v,cn=np.unique(np.round(l),return_counts=True)
        if len(v)<2: continue
        try: b,s,G,dfs=fit(l,f,w,q,Xc)
        except Exception: continue
        rows.append(dict(idx=j,anc=g,n_al=int(ok.sum()),n_per=G,sd_len=l.std(),modal_freq=cn.max()/len(l),n_distinct=len(v),len_p05=np.quantile(l,.05),len_p95=np.quantile(l,.95),mean_meth=np.average(f,weights=w),beta=b,se=s,z=b/s,df=dfs))
    if (k+1)%50==0: print(k+1,len(idxs),round(time.time()-t0),flush=True)
r=pd.DataFrame(rows); r.to_csv(OUT+"fig1/"+outname,index=False); print("rows",len(r),"loci",r.idx.nunique()); print(r.groupby("anc").agg(n=("idx","size"),med_alleles=("n_al","median"),med_z2=("z",lambda x: float(np.median(x**2)/0.4549))).to_string()); print("done",round(time.time()-t0))