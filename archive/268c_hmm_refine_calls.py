# 268c HMM refinement of CURRENT outlier calls (no rescue, no demotion). All calls stay called.
# Per call: refined start/end = longest HMM run (posterior>=PC) overlapping the call window; flag hmm_support (run>=MINRUN) is diagnostic only.
import os,sys,importlib.util,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE)
import numpy as np,pandas as pd
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
CA=h2.CA;K=pd.read_csv(CA+"run141_137k_all_calls_INTERNAL.csv")
FLANK=5;COVFRAC=0.8;DELTA=float(os.environ.get("DELTA","0.3"));PC=float(os.environ.get("PC","0.99"));LIMIT=int(os.environ.get("LIMIT","999"))
pil=pd.read_csv(CA+"hmm_pilot_INTERNAL.csv")[["idx","hit"]];out=[];nl=0
for j in pil.idx.astype(int):
    kk=K[K.idx==j]
    if len(kk)==0: continue
    uh,up,nm,cov=h2.matrix(j)
    lo,hi=kk.start.min(),kk.end.max();inw=np.where((up>=lo)&(up<=hi))[0]
    if len(inw)==0: continue
    a,b=max(inw.min()-FLANK,0),min(inw.max()+FLANK+1,len(up));pos=up[a:b]
    cv=cov[:,a:b];f=np.where(cv>=h2.MINCOV,nm[:,a:b]/np.maximum(cv,1),np.nan)
    keep=np.isfinite(f).mean(1)>=COVFRAC;uh2=uh[keep];f=f[keep];cv=cv[keep]
    hid={h:i for i,h in enumerate(uh2)};cid=(kk.person.astype(np.int64)*2+(kk.hap.astype(np.int64)-1))
    if len(uh2)<10: continue
    isold=np.isin(uh2,cid.values)
    if (~isold).sum()<10: continue
    p0c,tau2=h2.baseline(f[~isold],cv[~isold])
    P={s:h2.post(f,cv,p0c,tau2,DELTA,s) for s in (1,-1)}
    for (_,r),c in zip(kk.iterrows(),cid):
        if c not in hid: out.append(dict(idx=j,person=r.person,hap=r.hap,dir=r.dir,start=r.start,end=r.end,rstart=np.nan,rend=np.nan,hmm_support=0,covered=0));continue
        pr=P[1 if r.dir=="gain" else -1][hid[c]]>=PC;ov=(pos>=r.start-0)&(pos<=r.end)
        best=(0,None,None);i=0
        while i<len(pr):
            if pr[i]:
                k=i
                while k+1<len(pr) and pr[k+1]: k+=1
                if (ov[i:k+1].any()) and k-i+1>best[0]: best=(k-i+1,pos[i],pos[k])
                i=k+1
            else: i+=1
        out.append(dict(idx=j,person=r.person,hap=r.hap,dir=r.dir,start=r.start,end=r.end,rstart=best[1],rend=best[2],hmm_support=int(best[0]>=h2.MINRUN),covered=1))
    nl+=1;pd.DataFrame(out).to_csv(CA+"hmm_refine_calls_INTERNAL.csv",index=False);print("locus",j,nl,len(out),flush=True)
    if nl>=LIMIT: break
print("FINISHED",flush=True)
