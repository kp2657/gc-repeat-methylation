import sys,warnings,numpy as np,pandas as pd
# Per-locus robust spread in repeat units (IQR/1.349 and 1.4826*MAD of unit-rounded allele lengths), for the screened universe.
# usage: 02d_robust_spread_per_locus.py <universe arrays dir> <screen_supported csv> <out csv>
A0,SUP,OUT=sys.argv[1:4]
sc=pd.read_csv(SUP)
a1=np.load(A0.rstrip("/")+"/a1.npy",mmap_mode="r"); a2=np.load(A0.rstrip("/")+"/a2.npy",mmap_mode="r")
n=len(sc); iqr=np.full(n,np.nan); mad=np.full(n,np.nan)
idx=sc.bed_idx.values.astype(int); ml=sc.motif_len.values.astype(float); na=sc.n_alleles.values
CH=1000
for s in range(0,n,CH):
    e=min(n,s+CH); j=idx[s:e]
    X=np.concatenate([np.asarray(a1[j],float),np.asarray(a2[j],float)],axis=1)
    X[X<=0]=np.nan
    X=X/ml[s:e,None]
    cnt=np.sum(~np.isnan(X),axis=1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        q1,q3=np.nanpercentile(X,[25,75],axis=1); med=np.nanmedian(X,axis=1); m=np.nanmedian(np.abs(X-med[:,None]),axis=1)
    ok=(cnt>=10)&(na[s:e]>0)
    iqr[s:e]=np.where(ok,(q3-q1)/1.349,np.nan); mad[s:e]=np.where(ok,1.4826*m,np.nan)
    print(s,flush=True)
cols=[c for c in ["bed_idx","sd_units","tukey_frac","n_support","variable","outlier"] if c in sc.columns]
out=sc[cols].copy(); out["sigma_iqr"]=iqr; out["sigma_mad"]=mad
out.to_csv(OUT,index=False)
print("wrote",OUT,len(out),"rows; nan",int(np.isnan(iqr).sum()))
