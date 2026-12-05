# 214 person-clustered length test with person-level permutation null, from the 170i allele stores.
# per locus: y = region-mean methylation per allele (rm), x = within-locus length rank in [0,1] (ties averaged), centred within ancestry;
# stat = person-cluster sandwich z of the pooled slope (beta = top-vs-bottom rank difference in methylation).
# null: within ancestry, permute persons' length vectors among persons with the same number of alleles (keeps each person's alleles together), B perms.
import os,sys,pickle,numpy as np,pandas as pd
from scipy.stats import rankdata
H=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/")
SH=int(os.environ["SH"]);B=int(os.environ.get("B","300"))
st=pickle.load(open(H+"cpg_all/reg170i_all_s%d_alleles_INTERNAL.pkl"%SH,"rb"))
def stat(y,x,g,cl):
    xc=x.copy();yc=y.copy()
    for gg in np.unique(g):
        m=g==gg;xc[m]-=x[m].mean();yc[m]-=y[m].mean()
    sxx=(xc**2).sum()
    if sxx<1e-9: return np.nan,np.nan
    be=(xc*yc).sum()/sxx;e=yc-be*xc
    sc=np.bincount(cl,weights=xc*e);se=np.sqrt((sc**2).sum())/sxx
    return be,be/max(se,1e-12)
rows=[]
for j,v in st.items():
    rm=np.asarray(v["rm"],float);ok=np.isfinite(rm)
    if ok.sum()<100: continue
    hap=np.asarray(v["hap"])[ok];L=np.asarray(v["L"],float)[ok];y=rm[ok];g=pd.factorize(np.asarray(v["grp"])[ok])[0]
    x=rankdata(L)/len(L);per,cl=np.unique(hap//2,return_inverse=True)
    be,z=stat(y,x,g,cl)
    if not np.isfinite(z): continue
    # person structure
    npers=len(per);pg=np.zeros(npers,int);pg[cl]=g
    cnt=np.bincount(cl,minlength=npers)
    rng=np.random.RandomState(j+1);zs=[]
    # alleles ordered by person; x per allele; permute x among persons of same ancestry and same allele count
    order=np.argsort(cl,kind="stable");xs=x[order];starts=np.concatenate([[0],np.cumsum(cnt)[:-1]])
    grpkeys=pg*10+np.minimum(cnt,2)
    idxs={k:np.where(grpkeys==k)[0] for k in np.unique(grpkeys)}
    xo=x[order];yo=y[order];go=g[order];clo=cl[order]
    for b in range(B):
        perm=np.arange(npers)
        for k,ii in idxs.items(): perm[ii]=rng.permutation(ii)
        xn=np.empty_like(xo)
        for p in range(npers):
            q=perm[p];xn[starts[p]:starts[p]+cnt[p]]=xs[starts[q]:starts[q]+cnt[q]] if cnt[q]==cnt[p] else xs[starts[p]:starts[p]+cnt[p]]
        zs.append(stat(yo,xn,go,clo)[1])
    zs=np.array(zs);zs=zs[np.isfinite(zs)]
    rows.append(dict(idx=j,nal=len(y),npers=npers,beta=be,z=z,p_perm=(1+(np.abs(zs)>=abs(z)).sum())/(1+len(zs)),zperm_sd=float(zs.std())))
    if len(rows)%25==0: print(len(rows),len(st),flush=True)
pd.DataFrame(rows).to_csv(H+"run_2026-12-01/pcl214_s%d_INTERNAL.csv"%SH,index=False);print("DONE",len(rows),flush=True)
