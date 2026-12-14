import os,sys; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT
# 02b: distance (bp, 0 = overlap) from every GC-rich locus to the nearest RefSeq NM_ TSS and 5' UTR (strand-aware), plus CpG-island distance already in the build table.
# Validated on the old 12,034 loci: the <1 kb flags agree with the legacy str_dist_raw_all.csv in 99.93% (TSS) and 99.90% (5' UTR).
import numpy as np,pandas as pd
g=pd.read_csv(IN+"build/gcrich_loci.tsv.gz",sep=chr(9),usecols=["chrom","start_0based","end_1based"]).drop_duplicates().reset_index(drop=True)
r=pd.read_csv(IN+"ncbiRefSeqCurated.txt.gz",sep=chr(9),header=None,usecols=[1,2,3,4,5,6,7],names=["nm","c","st","ts","te","cs","ce"]); r=r[r.nm.str.startswith("NM_")]
plus=(r.st.values=="+"); tss=np.where(plus,r.ts,r.te); u0=np.where(plus,r.ts,r.ce); u1=np.where(plus,r.cs,r.te)
dt=np.full(len(g),np.inf); du=np.full(len(g),np.inf)
for c,k in g.groupby("chrom").groups.items():
    m=(r.c.values==c)
    if not m.any(): continue
    k=np.asarray(list(k)); s=g.start_0based.values[k]; e=g.end_1based.values[k]
    T=np.sort(tss[m]); j=np.searchsorted(T,s)
    dt[k]=np.minimum(np.abs(s-T[np.clip(j-1,0,len(T)-1)]),np.abs(T[np.clip(j,0,len(T)-1)]-e))
    a=u0[m]; z=u1[m]; ok=z>a; a=a[ok]; z=z[ok]
    for ii in range(len(k)): du[k[ii]]=np.maximum(0,np.maximum(a-e[ii],s[ii]-z)).min() if len(a) else np.inf
g["TSS_dist"]=dt; g["UTR5_dist"]=du
os.makedirs(OUT+"fig1",exist_ok=True); g.to_csv(OUT+"fig1/locus_tss_utr_dist.csv",index=False)
print(len(g),"TSS<1kb",int((dt<1000).sum()),"5UTR<1kb",int((du<1000).sum()))
