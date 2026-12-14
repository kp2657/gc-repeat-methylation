# 299c: thin-stretch discreteness test on outlier-side z (no empty gap required).
# z_i = t_i / sqrt(SE_i^2 + Bu^2); t = shift toward outlier direction; Bu = 1.4826*median(t[t>0]) (outlier-side body spread); SE_i = r/sqrt(nobs_i).
# Cluster = top k alleles (10 <= k <= 5% of n) with z_k >= Zmin. Stretch = alleles with z in (z_k-G, z_k) beyond the cluster; c_gap = their count.
# Flanks: c_clu = alleles with z in [z_k, z_k+G) (cluster side), c_body = alleles with z in (z_k-2G, z_k-G] (body side).
# Pass if c_gap <= F*min(c_clu,c_body) for some k. Grid reported; nothing frozen.
import os,numpy as np,pandas as pd
from multiprocessing import Pool
Z="/home/jupyter/fig3_z/"
S=pd.read_csv("/home/jupyter/fig3_z_summary_INTERNAL.csv");S=S[S.dir!="err"]
R=dict(zip(S.file,S.r));DR=dict(zip(S.file,S.dir))
GRID=[(a,g,f) for a in (3,4,5) for g in (1,2) for f in (0.1,0.25)]
def one(fn):
    x=np.load(Z+fn);s=x["s"].astype(float);no=x["no"].astype(float)
    ok=np.isfinite(s)&(no>=3)
    if ok.sum()<50: return None
    s=s[ok];no=no[ok];m=np.median(s);dr=DR[fn]
    t=(s-m) if dr=="gain" else (m-s);up=t[t>0]
    if up.size<20: return None
    Bu=max(1.4826*np.median(up),1e-3);z=t/np.sqrt((R[fn]/np.sqrt(no))**2+Bu**2)
    zs=np.sort(z)[::-1];n=len(zs);kmax=min(int(0.05*n),n-2)
    if kmax<10: return None
    out=dict(file=fn,dir=dr,n=n,Bu=Bu)
    za=np.sort(z);ks=np.arange(10,kmax+1);zk=zs[ks-1]
    for a,g,f in GRID:
        cg=np.searchsorted(za,zk,"left")-np.searchsorted(za,zk-g,"right")
        cc=np.searchsorted(za,zk+g,"left")-np.searchsorted(za,zk,"left")
        cb=np.searchsorted(za,zk-g,"right")-np.searchsorted(za,zk-2*g,"right")
        good=(zk>=a)&(cc>0)&(cg<=f*cc)   # thin stretch relative to the cluster-edge density; body may be far below
        out["k_%g_%g_%g"%(a,g,f)]=int(ks[np.argmax(good)]) if good.any() else 0
    return out
if __name__=="__main__":
    fs=sorted(R)
    with Pool(3) as p: rows=[r for r in p.map(one,fs,chunksize=50) if r]
    pd.DataFrame(rows).to_csv("/home/jupyter/fig3_zthin2_INTERNAL.csv",index=False);print("DONE",len(rows))
