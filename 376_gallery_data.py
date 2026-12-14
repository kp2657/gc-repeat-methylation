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

sel=pd.read_csv(CA+"fig3_gallery_sel_INTERNAL.csv")
os.makedirs("/home/jupyter/gal",exist_ok=True)
for n,r in enumerate(sel.itertuples()):
    if n%nsh!=sh: continue
    fn="/home/jupyter/gal/%d_%s.npz"%(int(r.idx),r.dir)
    if os.path.exists(fn): continue
    try:
        j=int(r.idx);uh,up,f,hg,isal=matrix(j);ix,X,Y=b.build_XY(j);X=np.asarray(X,float)
        pm={int(p):i for i,p in enumerate(ix)};pers=(uh//2).astype(int);hp=(uh%2).astype(int)
        keep=np.array([p in pm for p in pers]);pers=pers[keep];hp=hp[keep];f=f[keep]
        reg=(up>=r.rs)&(up<=r.re);hm=np.nanmean(f[:,reg],axis=1)
        pi=np.array([pm[int(p)] for p in pers]);Lp=np.nanmax(X,axis=1)
        order=np.argsort(-Lp,kind="stable");top=np.zeros(len(ix),bool);top[order[:int(r.k)]]=True
        lg=np.where(X[:,1]>X[:,0],1,0);islong=(hp==lg[pi])
        alen=np.where(islong,X[pi,lg[pi]],X[pi,1-lg[pi]])
        np.savez(fn,hm=hm,alen=alen,istop=top[pi],islong=islong)
    except Exception as ex: print("ERR",r.idx,repr(ex)[:80])
print("done",sh)
