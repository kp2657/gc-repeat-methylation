
import sys,os,glob,numpy as np,pandas as pd
SH=int(sys.argv[1]);NSH=int(sys.argv[2]);B=1999
C="outputs/cpg_all/"
E=pd.concat([pd.read_csv(f) for f in glob.glob(C+"effect6_s*_INTERNAL.csv")])[["idx","dir","k","ngrp"]].reset_index(drop=True)
def tails(x_g,rest_sorted,gain):
    n=len(rest_sorted)
    if gain: c=n-np.searchsorted(rest_sorted,x_g,side="left")   # #rest >= x
    else: c=np.searchsorted(rest_sorted,x_g,side="right")       # #rest <= x
    return (1.0+c)/(n+1.0)
def bj(p):
    p=np.sort(p);m=len(p);i=np.arange(1,m+1)/m
    ok=i>p
    if not ok.any(): return 0.0
    q=i[ok];t=p[ok]
    kl=q*np.log(q/t)+(1-q)*np.log(np.clip(1-q,1e-12,None)/np.clip(1-t,1e-12,None))
    return float(m*kl.max())
rng=np.random.default_rng(7)
rows=[]
for n,r in E.iterrows():
    if int(r.idx)%NSH!=SH: continue
    fn="/home/jupyter/gal2/%d_%s.npz"%(int(r.idx),r.dir)
    rec=dict(idx=int(r.idx),dir=r.dir,k=int(r.k))
    try:
        z=np.load(fn);hm=z["hm"];top=z["top"];ok=np.isfinite(hm);hm=hm[ok];top=top[ok]
        gain=r.dir=="gain";ng=int(top.sum());N=len(hm)
        obs=bj(tails(hm[top],np.sort(hm[~top]),gain))
        cnt=0
        for b in range(B):
            sel=np.zeros(N,bool);sel[rng.choice(N,ng,replace=False)]=True
            if bj(tails(hm[sel],np.sort(hm[~sel]),gain))>=obs: cnt+=1
        rec.update(ng=ng,N=N,bj=obs,p=(1+cnt)/(B+1))
    except Exception as ex: rec["note"]=repr(ex)[:80]
    rows.append(rec)
    pd.DataFrame(rows).to_csv(C+"bj6_s%d_INTERNAL.csv"%SH,index=False)
print("done",SH,len(rows))
