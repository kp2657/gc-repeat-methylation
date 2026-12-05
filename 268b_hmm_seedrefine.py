# 268b HMM seed-and-refine pilot: current outlier calls = draft; baseline fitted on NON-called haplotypes only (not the locus median);
# HMM may only add ("rescue") haplotypes under a strict gate. Reports kept/dropped (old calls) and rescued (new) per grid setting.
import os,sys,importlib.util,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE)
import numpy as np,pandas as pd
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
CA=h2.CA;K=pd.read_csv(CA+"run141_137k_all_calls_INTERNAL.csv")
FLANK=5;COVFRAC=0.8
GRID=[(d,pc,0.1) for d in (0.3,0.4,0.5) for pc in (0.99,0.999)]
pil=pd.read_csv(CA+"hmm_pilot_INTERNAL.csv")[["idx","hit"]]
rows=[];rng=np.random.RandomState(5)
for j,hit in zip(pil.idx.astype(int),pil.hit):
    kk=K[K.idx==j]
    if len(kk)==0: continue
    uh,up,nm,cov=h2.matrix(j)
    lo,hi=kk.start.min(),kk.end.max();inw=np.where((up>=lo)&(up<=hi))[0]
    if len(inw)==0: continue
    a,b=max(inw.min()-FLANK,0),min(inw.max()+FLANK+1,len(up))
    cov=cov[:,a:b];nm=nm[:,a:b]
    f=np.where(cov>=h2.MINCOV,nm/np.maximum(cov,1),np.nan)
    keep=(np.isfinite(f).mean(1)>=COVFRAC)
    if keep.sum()<10: continue
    uh2=uh[keep];f=f[keep];cov=cov[keep]
    old=set((kk.person.astype(np.int64)*2+(kk.hap.astype(np.int64)-1)).tolist());isold=np.array([h in old for h in uh2])
    if (~isold).sum()<10: continue
    p0c,tau2=h2.baseline(f[~isold],cov[~isold])
    sd=np.sqrt(tau2[None,:]+p0c[None,:]*(1-p0c[None,:])/np.maximum(cov,1))
    fs=np.where(np.isfinite(f),np.clip(p0c[None,:]+rng.randn(*f.shape)*sd,0,1),np.nan)
    for d,pc,pr in GRID:
        lab=h2.classify(f,cov,p0c,tau2,d,pc,pr);ls=h2.classify(fs,cov,p0c,tau2,d,pc,pr);c=(lab=="called")
        rows.append(dict(idx=j,hit=hit,delta=d,pc=pc,nhap=len(uh2),old=int(isold.sum()),kept=int((c&isold).sum()),dropped=int((~c&isold).sum()),rescued=int((c&~isold).sum()),nonold=int((~isold).sum()),null_called=int((ls=="called").sum()),ind=int((lab=="indeterminate").sum())))
    pd.DataFrame(rows).to_csv(CA+"hmm_seedrefine_INTERNAL.csv",index=False);print("locus",j,len(rows)//6,"loci",flush=True)
    if len(rows)//6>=int(os.environ.get("LIMIT","999")): break
pd.DataFrame(rows).to_csv(CA+"hmm_seedrefine_INTERNAL.csv",index=False);print("FINISHED",flush=True)
