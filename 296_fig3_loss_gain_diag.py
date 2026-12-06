# 296 Fig 3 loss-vs-gain diagnostics on two-state loci: coverage and CpG observation of outlier vs reference alleles,
# how close outliers sit to the 0/1 bound, and reference spread. Output g292b/diag296_INTERNAL.csv + printed summary.
import os,sys,glob,importlib.util,warnings;warnings.filterwarnings("ignore")
H=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,H);os.chdir(H)
import numpy as np,pandas as pd,collections as co
sp=importlib.util.spec_from_file_location("h2",H+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
h2.b.g=co.defaultdict(lambda: pd.DataFrame(columns=["idx","person","hap"]),h2.b.g)
OUTD=os.environ.get("OUTD","g292b");G=H+"outputs/cpg_all/"+OUTD+"/"
A=pd.read_csv(G+"audit_"+OUTD+"_INTERNAL.csv",index_col=0);ts=A[A.status=="two_state"]
O=pd.concat([pd.read_csv(f) for f in glob.glob(G+"g292_outliers_s*_INTERNAL.csv")])
K=pd.read_csv(h2.CA+os.environ.get("CALLS","run141_all")+"_calls_INTERNAL.csv",usecols=["idx","dir","start","end"])
def window(j,region,up):
    dn=region.rstrip("0123456789");ci=int(region[len(dn):]);kd=K[(K.idx==j)&(K.dir==dn)].sort_values("start");cid=[];c=0;end=-1e18
    for st,en in zip(kd.start.values,kd.end.values):
        if st>end: c+=1
        cid.append(c);end=max(end,en)
    kg=kd[np.array(cid)==ci];cf=np.array([((kg.start.values<=u)&(kg.end.values>=u)).mean() for u in up]);inw=np.where(cf>=0.5)[0]
    if len(inw)<5:
        w5=np.convolve(cf,np.ones(5),"valid");s0=int(np.argmax(w5));inw=np.arange(s0,s0+5)
    return inw
rows=[]
for n,(j,r) in enumerate(ts.iterrows()):
    uh,up,nm,cov=h2.matrix(j);inw=window(j,r.region,up);f=np.where(cov>=h2.MINCOV,nm/np.maximum(cov,1),np.nan)[:,inw]
    rm=np.nanmean(f,1);ok=~np.isnan(rm);out=np.isin(uh,O[O.idx==j].hapid.values)&ok;ref=ok&~out
    cv=cov[:,inw].astype(float);obs=np.isfinite(f).mean(1)
    rows.append(dict(idx=j,dir=r.dir,n_out=int(out.sum()),cov_out=np.nanmean(np.where(cv[out]>0,cv[out],np.nan)),cov_ref=np.nanmean(np.where(cv[ref]>0,cv[ref],np.nan)),
        obs_out=obs[out].mean(),obs_ref=obs[ref].mean(),rm_out_med=np.median(rm[out]),rm_ref_med=np.median(rm[ref]),rm_ref_iqr=np.subtract(*np.percentile(rm[ref],[75,25])),
        frac_exact_bound=float(np.mean((rm[out]==0) if r.dir=="loss" else (rm[out]==1))),ncpg=len(inw)))
    if n%25==0: print(n,len(ts),flush=True)
D=pd.DataFrame(rows);D.to_csv(G+"diag296_INTERNAL.csv",index=False)
print(D.groupby("dir")[["n_out","cov_out","cov_ref","obs_out","obs_ref","rm_out_med","rm_ref_med","rm_ref_iqr","frac_exact_bound","ncpg"]].median().round(3).to_string())
