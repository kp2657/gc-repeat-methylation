# 299f: body structure per region = number of common states (peaks holding >=5% of alleles) in the allele-shift histogram.
import os,numpy as np,pandas as pd
from multiprocessing import Pool
Z="/home/jupyter/fig3_z/"
S=pd.read_csv("/home/jupyter/fig3_z_summary_INTERNAL.csv");S=S[S.dir!="err"];DR=dict(zip(S.file,S.dir))
def one(fn):
    x=np.load(Z+fn);s=x["s"].astype(float);no=x["no"]
    s=s[np.isfinite(s)&(no>=3)]
    if len(s)<50: return None
    h,_=np.histogram(s,bins=20,range=(-1,1));h=h/len(s)
    sm=np.convolve(h,np.ones(3)/3,"same")
    pk=[i for i in range(20) if sm[i]>=0.05 and sm[i]>=sm[max(i-1,0)] and sm[i]>=sm[min(i+1,19)] and (i==0 or sm[i]>sm[i-1] or True)]
    # merge adjacent peak bins
    modes=0;prev=-9
    for i in pk:
        if i-prev>1: modes+=1
        prev=i
    return dict(file=fn,dir=DR[fn],n=len(s),modes=modes)
if __name__=="__main__":
    with Pool(2) as p: rows=[r for r in p.map(one,sorted(DR),chunksize=50) if r]
    pd.DataFrame(rows).to_csv("/home/jupyter/fig3_modes_INTERNAL.csv",index=False);print("DONE",len(rows))
