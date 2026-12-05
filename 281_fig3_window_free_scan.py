import os,sys,importlib.util,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE);os.chdir(HERE)
import numpy as np,pandas as pd
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
R7=pd.read_csv(h2.CA+"rule7_alleles_INTERNAL.csv");MARG=0.15;FL=1000
def kad(row):
    best=0.0;cur=0.0
    for v in row:
        if v!=v: continue
        cur=max(0.0,cur+v);best=max(best,cur)
    return best
def thr(sc,null,fdr):
    for t in np.sort(np.unique(sc[sc>0]))[::-1][:0]: pass
    cand=np.sort(np.unique(sc))
    ok=None
    for t in cand:
        n_all=(sc>=t).sum();n_null=(sc[null]>=t).sum()
        if n_all>0 and n_null/n_all<=fdr: ok=t;break
    return ok
out=[];rows=[]
for j in (1802,5395,4370,3083):
    r=R7[R7.idx==j].set_index("hapid");uh,up,nm,cov=h2.matrix(j)
    f=np.where(cov>=h2.MINCOV,nm/np.maximum(cov,1),np.nan);cs=(up>=-FL)&(up<=FL);F=f[:,cs];p0=np.nanmedian(F,0)
    ok=np.isfinite(F).sum(1)>=0.5*F.shape[1];sc_=r.reindex(uh).seed_class.values
    null=(sc_=="ref")
    for dn,sg in (("gain",1),("loss",-1)):
        D=sg*(F-p0[None,:])-MARG
        s=np.array([kad(x) for x in D])
        for fd in (0.10,0.05):
            t=thr(s[ok],null[ok],fd)
            n=int(((s>=t)&ok).sum()) if t is not None else 0
            nn=int(((s>=t)&ok&null).sum()) if t is not None else 0
            out.append((j,dn,fd,None if t is None else round(float(t),2),n,nn))
        rows.append(pd.DataFrame(dict(idx=j,hapid=uh,seed_class=sc_,dir=dn,score=s,ok=ok)))
    print(j,"alleles",int(ok.sum()),"ref(null)",int((null&ok).sum()),flush=True)
pd.concat(rows).to_csv(h2.CA+"scan281_scores_INTERNAL.csv",index=False)
print("locus dir fdr thr n_out n_ref_in_out")
for o in out: print(*o,flush=True)
