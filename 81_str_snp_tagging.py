# 81: how well do nearby SNPs (ACAF, short-read WGS) tag the length of each of the 123 loci of interest?
# y = sum of the two allele lengths (repeat units; long-read TRGT calls) per person, residualized on predicted ancestry; X = common SNPs (MAF>=1%) within +-500 kb.
# Metrics: best single-SNP r2; ridge on the top-300 SNPs (screening inside each fold), 5-fold CV R2; same with y permuted (null).
# Usage: python 81_str_snp_tagging.py <chrom>   Output: outputs/fig1/snp_tagging/<chrom>.csv (person-level genotypes stay in ~/tag)
import os,sys,subprocess,numpy as np,pandas as pd
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import KFold
P=os.path.dirname(os.path.abspath(__file__))+"/"; O=P+"outputs/fig1/"; T=os.path.expanduser("~/tag/"); WIN=500000
ch=sys.argv[1]; os.makedirs(T,exist_ok=True); os.makedirs(O+"snp_tagging",exist_ok=True)
L=pd.read_csv(O+"loci123.csv"); L=L[L.chrom==ch]
cov=pd.read_csv(O+"person_covariates.csv"); cp=cov.person.astype(str).values; pos={p:i for i,p in enumerate(cp)}
A=np.load(P+"inputs/trgt_parsed/long_len_loci_major.npy",mmap_mode="r"); S=np.load(P+"inputs/trgt_parsed/short_len_loci_major.npy",mmap_mode="r")
Q=os.path.expanduser("~/workspace/vwb-aou-datasets-controlled-v9/v9/wgs/short_read/snpindel/acaf_threshold/pgen/acaf_threshold.")+ch
with open(T+ch+".ranges","w") as f:
    for r in L.itertuples(): f.write("%s\t%d\t%d\t%d\n"%(ch.replace("chr","chr"),max(1,r.s-WIN),r.e+WIN,r.idx))
if not os.path.exists(T+ch+".raw"):
    subprocess.run("plink2 --pfile %s --keep %skeep.txt --extract bed1 %s%s.ranges --maf 0.01 --snps-only just-acgt --max-alleles 2 --export A --out %s%s --threads 4 > %s%s.plink.log 2>&1"%(Q,T,T,ch,T,ch,T,ch),shell=True)
G=pd.read_csv(T+ch+".raw",sep="\t",low_memory=False); pid=G.IID.astype(str).values
snp=[c.rsplit("_",1)[0] for c in G.columns[6:]]
bp=np.array([int(s.split(":")[1]) for s in snp]); X=G.iloc[:,6:].values.astype(np.float32)
anc_all=pd.get_dummies(cov.set_index(cov.person.astype(str)).loc[pid,"anc"]).values.astype(float)
def cv_ridge(Xs,yv,seed=1,topk=300):
    pr=np.zeros(len(yv))
    for tr,te in KFold(5,shuffle=True,random_state=seed).split(Xs):
        a=Xs[tr]; b=yv[tr]-yv[tr].mean(); ix=np.argsort(-np.abs(a.T@b))[:topk]
        m=RidgeCV(alphas=np.logspace(0,5,10)).fit(a[:,ix],b); pr[te]=m.predict(Xs[te][:,ix])+yv[tr].mean()
    return 1-((yv-pr)**2).sum()/((yv-yv.mean())**2).sum()
rows=[]
for r in L.itertuples():
    y=np.array([A[r.idx][pos[p]]+S[r.idx][pos[p]] for p in pid],dtype=float); ok=np.isfinite(y)&(y>0)
    m=(bp>=r.s-WIN)&(bp<=r.e+WIN); Xl=X[ok][:,m].astype(float); yy=y[ok]
    good=np.isfinite(Xl).mean(0)>0.95; Xl=Xl[:,good]; Xl=np.where(np.isnan(Xl),np.nanmean(Xl,axis=0),Xl); Xl=Xl[:,Xl.std(0)>0]
    Z=np.c_[np.ones(ok.sum()),anc_all[ok]]; yr=yy-Z@np.linalg.lstsq(Z,yy,rcond=None)[0]
    Xs=(Xl-Xl.mean(0))/Xl.std(0); r2=(Xs.T@(yr-yr.mean())/len(yr)/yr.std())**2
    near=np.abs(bp[m][good][:Xl.shape[1]]-(r.s+r.e)//2)<=50000 if Xl.shape[1]==m.sum() else None
    d=dict(idx=r.idx,cls=r.cls,n_persons=int(ok.sum()),n_snps=Xl.shape[1],y_sd=float(yy.std()),best_r2=float(r2.max()) if Xl.shape[1] else np.nan)
    if Xl.shape[1]>=10 and yy.std()>0:
        d["ridge_cv_r2"]=cv_ridge(Xs,yr); d["perm_cv_r2"]=cv_ridge(Xs,np.random.default_rng(0).permutation(yr))
    rows.append(d); print(ch,r.idx,d,flush=True)
pd.DataFrame(rows).to_csv(O+"snp_tagging/"+ch+".csv",index=False)
