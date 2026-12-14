# 299i: funnel for the methylation-unit rule. Stage counts per region (assessed alleles n, t = shift toward outlier direction vs median shift).
# A: >=10 alleles with t>=Delta; B: A and those alleles <=5% of n; C: B and a gap D_k>=Delta below the group (edge to 5th allele below); D: C and compact (W<=0.5 D).
import os,numpy as np,pandas as pd
from multiprocessing import Pool
Z="/home/jupyter/fig3_z/"
S=pd.read_csv("/home/jupyter/fig3_z_summary_INTERNAL.csv");S=S[S.dir!="err"];DR=dict(zip(S.file,S.dir))
DEL=(0.2,0.3)
def one(fn):
    x=np.load(Z+fn);s=x["s"].astype(float);no=x["no"].astype(float);ok=np.isfinite(s)&(no>=3)
    if ok.sum()<50: return None
    s=s[ok];m=np.median(s);dr=DR[fn];t=(s-m) if dr=="gain" else (m-s)
    ts=np.sort(t)[::-1];n=len(ts);out=dict(file=fn,dir=dr,n=n)
    for a in DEL:
        na=int((t>=a).sum());out["A_%g"%a]=int(na>=10);out["B_%g"%a]=int(10<=na<=0.05*n)
        kmax=min(int(0.05*n),n-6);C=Dd=0
        if kmax>=10:
            ks=np.arange(10,kmax+1);D=ts[ks-1]-ts[ks+4];W=ts[0]-ts[ks-1]
            c=(ts[ks-1]>=a)&(D>=a);C=int(c.any());Dd=int((c&(W<=0.5*D)).any())
        out["C_%g"%a]=C;out["D_%g"%a]=Dd
    return out
if __name__=="__main__":
    with Pool(2) as p: rows=[r for r in p.map(one,sorted(DR),chunksize=50) if r]
    pd.DataFrame(rows).to_csv("/home/jupyter/fig3_funnel_INTERNAL.csv",index=False);print("DONE",len(rows))
