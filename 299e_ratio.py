# 299d: local-separation rule. t = shift toward outlier direction (gain: s-m, loss: m-s). Top-k alleles by t form the candidate group (10<=k<=5% of n).
# Separation S_k=(t_k - t_(k+5))/noise: distance from the group edge to the 5th allele below it; compactness W_k=(t_1 - t_k)/noise: width of the group.
# noise = max(median allele SE, 0.01) with SE_i = r/sqrt(nobs_i). Pass if S_k>=S0 and W_k<=c*S_k. Grid reported; nothing frozen.
import os,numpy as np,pandas as pd
from multiprocessing import Pool
Z="/home/jupyter/fig3_z/"
S=pd.read_csv("/home/jupyter/fig3_z_summary_INTERNAL.csv");S=S[S.dir!="err"]
R=dict(zip(S.file,S.r));DR=dict(zip(S.file,S.dir))
GRID=[(a,c) for a in (5,10,20) for c in (0.5,1.0)]
def one(fn):
    x=np.load(Z+fn);s=x["s"].astype(float);no=x["no"].astype(float)
    ok=np.isfinite(s)&(no>=3)
    if ok.sum()<50: return None
    s=s[ok];no=no[ok];m=np.median(s);dr=DR[fn]
    t=(s-m) if dr=="gain" else (m-s)
    noise=max(float(np.median(R[fn]/np.sqrt(no))),0.01)
    ts=np.sort(t)[::-1];n=len(ts);kmax=min(int(0.05*n),n-6)
    if kmax<10: return None
    ks=np.arange(10,kmax+1);Sk=(ts[ks-1]-ts[ks+4])/noise;Wk=(ts[0]-ts[ks-1])/noise
    out=dict(file=fn,dir=dr,n=n,noise=noise)
    okk=(ts[ks-1]>0)&(Sk>=5)
    if okk.any():
        ratio=Wk[okk]/Sk[okk];j=int(np.argmin(ratio));kk=ks[okk][j]
        out.update(best_ratio=float(ratio[j]),k=int(kk),S=float(Sk[okk][j]),W=float(Wk[okk][j]),
                   t1=float(ts[0]),tk=float(ts[kk-1]),frac=float(kk/n))
    return out
if __name__=="__main__":
    fs=sorted(R)
    with Pool(3) as p: rows=[r for r in p.map(one,fs,chunksize=50) if r]
    pd.DataFrame(rows).to_csv("/home/jupyter/fig3_ratio_INTERNAL.csv",index=False);print("DONE",len(rows))
