# 299g: simple rule in methylation units. t = shift toward outlier direction (gain: s-m, loss: m-s), same for both directions.
# Group = top-k alleles by t (10<=k<=5% of n). Extreme: D_k = t_k - t_(k+5) >= DELTA (edge to 5th allele below, absolute methylation).
# Compact: Wd_k = t_1 - t_k <= C * D_k. Pass if both. Grid reported; nothing frozen.
import os,numpy as np,pandas as pd
from multiprocessing import Pool
Z="/home/jupyter/fig3_z/"
S=pd.read_csv("/home/jupyter/fig3_z_summary_INTERNAL.csv");S=S[S.dir!="err"];DR=dict(zip(S.file,S.dir))
GRID=[(a,c) for a in (0.2,0.3,0.4,0.5) for c in (0.25,0.5,1.0)]
def one(fn):
    x=np.load(Z+fn);s=x["s"].astype(float);no=x["no"].astype(float)
    ok=np.isfinite(s)&(no>=3)
    if ok.sum()<50: return None
    s=s[ok];m=np.median(s);dr=DR[fn];t=(s-m) if dr=="gain" else (m-s)
    ts=np.sort(t)[::-1];n=len(ts);kmax=min(int(0.05*n),n-6)
    if kmax<10: return None
    ks=np.arange(10,kmax+1);D=ts[ks-1]-ts[ks+4];W=ts[0]-ts[ks-1]
    out=dict(file=fn,dir=dr,n=n)
    for a,c in GRID:
        good=(ts[ks-1]>0)&(D>=a)&(W<=c*D)
        out["k_%g_%g"%(a,c)]=int(ks[np.argmax(good)]) if good.any() else 0
    return out
if __name__=="__main__":
    with Pool(2) as p: rows=[r for r in p.map(one,sorted(DR),chunksize=50) if r]
    pd.DataFrame(rows).to_csv("/home/jupyter/fig3_abs_INTERNAL.csv",index=False);print("DONE",len(rows))
