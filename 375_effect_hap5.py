"""367: per-locus effect for the paired set: region methylation on the LONG haplotype of the top-k persons vs all rest haplotypes (delta = mean top-long minus mean rest). Loci: Tier A final set plus all autosomal windows with paired score>=1 and a region. Usage: python 367_effect_paired.py SHARD NSH"""
import glob,sys,os,numpy as np,pandas as pd
sh=int(sys.argv[1]);nsh=int(sys.argv[2]);sys.argv=["x","0","16"]
src=open("344_cpgfirst_scan.py").read();src=src[:src.index("def scan_locus")];exec(src)
from collections import defaultdict
_gg=defaultdict(lambda: pd.DataFrame({"person":[],"hap":[]}));_gg.update(b.g);b.g=_gg
CA="outputs/cpg_all/"
d0=pd.read_pickle("/home/jupyter/paired2_all.pkl")[["idx","chrom"]].drop_duplicates("idx")
d=pd.concat([pd.read_csv(f) for f in glob.glob(CA+"hap5_s*_INTERNAL.csv")]).merge(d0,on="idx",how="left")
d=d[~d.chrom.isin(["chrX","chrY","chrM"])].copy()
d["score"]=d[["gain_s","loss_s"]].max(axis=1);d["dir"]=np.where(d.gain_s>=d.loss_s,"gain","loss")
for p in ["k","rs","re","rn"]: d[p]=np.where(d.dir=="gain",d["gain_"+p],d["loss_"+p])
tA=set()
L=d[d.rs.notna()].sort_values("idx")
out=CA+"effect5_s%d_INTERNAL.csv"%sh
done=set(pd.read_csv(out).idx) if os.path.exists(out) else set()
res=list(pd.read_csv(out).to_dict("records")) if os.path.exists(out) else []
for n,r in enumerate(L.itertuples()):
    if n%nsh!=sh: continue
    j=int(r.idx)
    if j in done: continue
    rec=dict(idx=j,dir=r.dir,called=int(j in tA),k=int(r.k),rn=r.rn,score=r.score)
    try:
        uh,up,f,hg,isal=matrix(j);ix,X,Y=b.build_XY(j);X=np.asarray(X,float)
        pm={int(p):i for i,p in enumerate(ix)};pers=(uh//2).astype(int);hp=(uh%2).astype(int)
        keep=np.array([p in pm for p in pers]);pers=pers[keep];hp=hp[keep];f=f[keep]
        reg=(up>=r.rs)&(up<=r.re);hm=np.nanmean(f[:,reg],axis=1)
        pi=np.array([pm[int(p)] for p in pers]);Lp=np.nanmax(X,axis=1)
        order=np.argsort(-Lp,kind="stable");top=np.zeros(len(ix),bool);top[order[:int(r.k)]]=True
        lg=np.where(X[:,1]>X[:,0],1,0)
        istop=top[pi];islong=(hp==lg[pi])
        a=hm[istop&islong&np.isfinite(hm)];o=hm[istop&~islong&np.isfinite(hm)];rr=hm[~istop&np.isfinite(hm)]
        rec.update(top=float(np.mean(a)) if len(a) else np.nan,top_other=float(np.mean(o)) if len(o) else np.nan,rest=float(np.mean(rr)) if len(rr) else np.nan,ntop=len(a))
        rec["delta"]=rec["top"]-rec["rest"]
    except Exception as e: rec["note"]=repr(e)[:80]
    res.append(rec)
    if len(res)%10==0: pd.DataFrame(res).to_csv(out,index=False)
pd.DataFrame(res).to_csv(out,index=False)
print("done",sh,len(res))
