# 299b: per-allele z scores for every dumped candidate region (no thresholds applied here).
# For region f (alleles x CpGs): shift_ik = f_ik - median_k(f); allele shift s_i = mean_k(shift_ik) over observed CpGs;
# body location m = median(s); body spread B = 1.4826*MAD(s); per-CpG residual sd r = pooled sd of (shift_ik - s_i) over alleles within +-1.5B of m;
# allele SE_i = r/sqrt(nobs_i); z_i = (s_i - m)/sqrt(SE_i^2 + B^2); zd = z for gain regions, -z for loss regions (positive = outlier direction).
import os,sys,numpy as np,pandas as pd
from multiprocessing import Pool
D="/home/jupyter/fig3_dump_cpg/";O="/home/jupyter/fig3_z/";os.makedirs(O,exist_ok=True)
def one(fn):
    try:
        x=np.load(D+fn);F=x["f"].astype(np.float32);n,k=F.shape
        dr="gain" if "_gain" in fn else "loss"
        cm=np.nanmedian(F,0);S=F-cm;no=np.isfinite(S).sum(1)
        s=np.nanmean(S,1);m=np.nanmedian(s);B=1.4826*np.nanmedian(np.abs(s-m))
        B=max(B,1e-3)
        core=np.abs(s-m)<=1.5*B
        R=(S-s[:,None])[core];r=np.sqrt(np.nanmean(R**2)) if R.size else np.nan
        se=r/np.sqrt(np.maximum(no,1));z=(s-m)/np.sqrt(se**2+B**2)
        zd=z if dr=="gain" else -z
        np.savez_compressed(O+fn,zd=zd.astype(np.float16),s=s.astype(np.float16),no=no.astype(np.int16))
        q=np.nanpercentile(zd,[50,90,99,99.9])
        return dict(file=fn,dir=dr,n=n,ncpg=k,m=m,B=B,r=r,medse=float(np.nanmedian(se)),q50=q[0],q90=q[1],q99=q[2],q999=q[3],
                    f3=float((zd>3).mean()),f5=float((zd>5).mean()),f8=float((zd>8).mean()),n3=int((zd>3).sum()),n5=int((zd>5).sum()))
    except Exception as e:
        return dict(file=fn,dir="err",n=0,err=str(e)[:80])
if __name__=="__main__":
    fs=sorted(f for f in os.listdir(D) if f.endswith(".npz"))
    with Pool(int(os.environ.get("NP","2"))) as p: rows=p.map(one,fs,chunksize=50)
    pd.DataFrame(rows).to_csv("/home/jupyter/fig3_z_summary_INTERNAL.csv",index=False)
    print("DONE",len(rows),sum(r["dir"]=="err" for r in rows))
