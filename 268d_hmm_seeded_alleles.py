# 268d seeded two-class HMM on EVERY allele (Kenneth 12-05): current calls seed reference (non-called) and outlier (called, per direction) emission profiles;
# outlier mean per CpG = median f over called alleles whose call window covers that CpG. Alleles may move either way; moves tagged. No fixed delta.
import os,sys,importlib.util,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE)
import numpy as np,pandas as pd
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
CA=h2.CA;K=pd.read_csv(CA+"run141_137k_all_calls_INTERNAL.csv")
FLANK=5;COVFRAC=float(os.environ.get("COVFRAC","0.8"));PC=float(os.environ.get("PC","0.99"));LIMIT=int(os.environ.get("LIMIT","10"));MINSEED=3
pil=pd.read_csv(CA+"hmm_pilot_INTERNAL.csv")[["idx","hit"]] if not os.environ.get("LOCI") else pd.DataFrame({"idx":[int(x) for x in os.environ["LOCI"].split(",")],"hit":1});out=[];nl=0;OUTF=os.environ.get("OUTF","hmm_seeded_alleles_INTERNAL.csv")
def runs(m,pos):
    best=(0,None,None);i=0
    while i<len(m):
        if m[i]:
            k=i
            while k+1<len(m) and m[k+1]:k+=1
            if k-i+1>best[0]:best=(k-i+1,pos[i],pos[k])
            i=k+1
        else:i+=1
    return best
for j in pil.idx.astype(int):
    kk=K[K.idx==j]
    if len(kk)==0: continue
    uh,up,nm,cov=h2.matrix(j)
    lo,hi=kk.start.min(),kk.end.max();inw=np.where((up>=lo)&(up<=hi))[0]
    if len(inw)==0: continue
    a,b=max(inw.min()-FLANK,0),min(inw.max()+FLANK+1,len(up));pos=up[a:b]
    cv=cov[:,a:b];f=np.where(cv>=h2.MINCOV,nm[:,a:b]/np.maximum(cv,1),np.nan)
    keep=np.isfinite(f).mean(1)>=COVFRAC;uh2=uh[keep];f=f[keep];cv=cv[keep]
    if len(uh2)<10: continue
    cid=(kk.person.astype(np.int64)*2+(kk.hap.astype(np.int64)-1)).values;seed=np.isin(uh2,cid)
    if (~seed).sum()<10: continue
    p0c,tau2=h2.baseline(f[~seed],cv[~seed])
    hid={h:i for i,h in enumerate(uh2)};Pst={};dirs={}
    for dr,sg in (("gain",1),("loss",-1)):
        kd=kk[kk.dir==dr];cd=(kd.person.astype(np.int64)*2+(kd.hap.astype(np.int64)-1)).values
        rows=[(hid[c],s,e) for c,s,e in zip(cd,kd.start,kd.end) if c in hid]
        if len(rows)<MINSEED: continue
        mo=p0c.copy()
        for ci,p in enumerate(pos):
            v=[f[r,ci] for r,s,e in rows if s<=p<=e and np.isfinite(f[r,ci])]
            if len(v)>=MINSEED: mo[ci]=np.median(v)
        if np.abs(mo-p0c).max()<0.05: continue
        Pst[dr]=h2.post(f,cv,p0c,tau2,mo-p0c,1);dirs[dr]=sg
    sd=dict(zip(uh2[seed],[None]*seed.sum()))
    seeddir={c:d for c,d in zip(cid,kk.dir)}
    for i,h in enumerate(uh2):
        best=(0,None,None,None)
        for dr,P in Pst.items():
            r=runs(P[i]>=PC,pos)
            if r[0]>best[0]:best=(r[0],r[1],r[2],dr)
        hm=int(best[0]>=h2.MINRUN);sd_=int(seed[i])
        out.append(dict(idx=j,hapid=int(h),seed=sd_,hmm=hm,dir=best[3] if hm else seeddir.get(h,""),rstart=best[1] if hm else np.nan,rend=best[2] if hm else np.nan,move="none" if hm==sd_ else ("promoted" if hm else "demoted")))
    nl+=1;pd.DataFrame(out).to_csv(CA+OUTF,index=False);print("locus",j,nl,len(out),flush=True)
    if nl>=LIMIT:break
print("FINISHED",flush=True)
