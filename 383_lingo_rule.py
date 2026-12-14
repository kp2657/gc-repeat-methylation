# 383_lingo_rule.py -- frozen Fig 3 call rule (2026-12-12). Reads effect6_s*_INTERNAL.csv + /home/jupyter/gal2/*.npz
import glob,numpy as np,pandas as pd
C='/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/cpg_all/'
E=pd.concat([pd.read_csv(f) for f in glob.glob(C+'effect6_s*_INTERNAL.csv')])[['idx','dir','dmean']].reset_index(drop=True)
rows=[]
for r in E.itertuples():
    z=np.load('/home/jupyter/gal2/%d_%s.npz'%(r.idx,r.dir));hm=z['hm'];hl=z['hl'];top=z['top']
    ok=np.isfinite(hm)&np.isfinite(hl);hm=hm[ok];hl=hl[ok];top=top[ok]
    p90=np.percentile(hl[~top],90);ref=hm[(~top)&(hl<=p90)];g=hm[top];gain=r.dir=='gain'
    lo,hi=np.percentile(ref,[5,95]);w=hi-lo
    t=hi+w if gain else lo-w;nb=int((g>t).sum()) if gain else int((g<t).sum())
    rows.append(dict(idx=r.idx,dir=r.dir,ng=len(g),w=w,thr=t,nb=nb,d=(1 if gain else -1)*r.dmean))
R=pd.DataFrame(rows);R['call']=R.nb>=3;R.to_csv(C+'proto_lingo_INTERNAL.csv',index=False)
print('calls',int(R.call.sum()),'of',len(R))
