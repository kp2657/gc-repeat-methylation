"""360: allele-specificity of called regions. For top-k persons (longest allele): region methylation on the LONG haplotype vs the OTHER haplotype of the same persons, each vs the median haplotype in the rest. Assumes X columns = hap1,hap2 aligned with uh%2. Usage: python 360_allele_specific.py SHARD NSH"""
import sys,numpy as np,pandas as pd
sh=int(sys.argv[1]);nsh=int(sys.argv[2])
src=open("344_cpgfirst_scan.py").read();src=src[:src.index("def scan_locus")];exec(src)
from collections import defaultdict
_gg=defaultdict(lambda: pd.DataFrame({'person':[],'hap':[]}));_gg.update(b.g);b.g=_gg
CA="outputs/cpg_all/"
called=pd.read_csv(CA+"dyn2_called_t4_INTERNAL.csv");rows=[]
for n,r in enumerate(called.itertuples()):
    if n%nsh!=sh: continue
    j=int(r.idx);d=r.dir;k=int(r.k)
    try:
        uh,up,f,hg,isal=matrix(j);ix,X,Y=b.build_XY(j);X=np.asarray(X,float);pmap={int(p):i for i,p in enumerate(ix)}
        pers=(uh//2).astype(int);hap=(uh%2).astype(int);keep=np.array([p in pmap for p in pers]);f=f[keep];pers=pers[keep];hap=hap[keep]
        reg=(up>=r.rs)&(up<=r.re);hm=np.nanmean(f[:,reg],axis=1);Lp=np.nanmax(X,axis=1)
        top=set(np.argsort(-Lp,kind="stable")[:k].tolist());Lh=[];Sh=[];Rs=[]
        for rr in range(len(hm)):
            if not np.isfinite(hm[rr]): continue
            pi=pmap[int(pers[rr])]
            if pi in top:
                lh=int(np.nanargmax(X[pi]));(Lh if hap[rr]==lh else Sh).append(hm[rr])
            else: Rs.append(hm[rr])
        med=np.nanmedian(Rs);het=np.mean([X[i,0]!=X[i,1] for i in top if np.isfinite(X[i]).all()])
        rows.append((j,d,k,len(Lh),len(Sh),np.mean(Lh)-med,np.mean(Sh)-med,het,med))
    except Exception as e: rows.append((j,d,k,0,0,np.nan,np.nan,np.nan,np.nan))
    pd.DataFrame(rows,columns=["idx","dir","k","nlong","nother","d_long","d_other","het_frac","rest_med"]).to_csv(CA+"allele_spec2_s%d_INTERNAL.csv"%sh,index=False)
