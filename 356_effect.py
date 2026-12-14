"""356: per-locus region effect size for Fig 3 C/D. Called 54 + 23 Jadhav best windows + 300 random scored non-called (fixed seed). Effect = mean region methylation (person-level max over haps for gain, min for loss) in top-k longest persons minus median of rest. Usage: python 356_effect.py SHARD NSH"""
import sys,numpy as np,pandas as pd
sh=int(sys.argv[1]);nsh=int(sys.argv[2])
exec(open("344_cpgfirst_scan.py").read().split("KGRID~")[0].replace("KGRID~","KGRID=")) if False else None
src=open("344_cpgfirst_scan.py").read();src=src[:src.index("def scan_locus")];exec(src)
CA="outputs/cpg_all/"
called=pd.read_csv(CA+"cpgfirst_called_final_INTERNAL.csv")
obs=pd.concat([pd.read_csv(f) for f in __import__("glob").glob(CA+"cpgfirst_outl_[sx]*_INTERNAL.csv")]).drop_duplicates("idx")
obs["sc"]=obs[["gain_s","loss_s"]].max(axis=1);rest=obs[(~obs.idx.isin(called.idx))&(obs.sc>=1.0)]
jobs=[(int(r.idx),r.dir,r.rs,r.re,int(r.k),1) for r in called.itertuples()]
for r in rest.itertuples():
    d="gain" if r.gain_s>=r.loss_s else "loss";rs=getattr(r,d+"_rs");re_=getattr(r,d+"_re");kk=getattr(r,d+"_k")
    if rs==rs and kk>=5: jobs.append((int(r.idx),d,rs,re_,int(kk),0))
rows=[]
for n,(j,d,rs,re_,k,c) in enumerate(jobs):
    if n%nsh!=sh: continue
    try:
        uh,up,f,hg,isal=matrix(j);ix,X,Y=b.build_XY(j);Lp=np.nanmax(X,axis=1).astype(float);pmap={int(p):i for i,p in enumerate(ix)}
        pers=(uh//2).astype(int);keep=np.array([p in pmap for p in pers]);f=f[keep];pers=pers[keep]
        cols=(up>=rs)&(up<=re_);v=np.nanmean(f[:,cols],axis=1)
        pi=np.array([pmap[int(p)] for p in pers]);S=np.full(len(ix),np.nan)
        for i in np.unique(pi):
            w=v[pi==i];w=w[np.isfinite(w)]
            if len(w): S[i]=w.max() if d=="gain" else w.min()
        o=np.argsort(-Lp,kind="stable");top=o[:k];rst=np.setdiff1d(np.arange(len(ix)),top)
        delta=np.nanmean(S[top])-np.nanmedian(S[rst])
        rows.append((j,d,c,k,delta,np.nanmean(S[top]),np.nanmedian(S[rst])))
    except Exception as e: rows.append((j,d,c,k,np.nan,np.nan,np.nan))
    pd.DataFrame(rows,columns=["idx","dir","called","k","delta","top","rest"]).to_csv(CA+"effect_s%d_INTERNAL.csv"%sh,index=False)
