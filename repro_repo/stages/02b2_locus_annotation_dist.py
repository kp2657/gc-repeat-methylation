# 02b2: per-locus annotation distances (bp; 0 = overlap) for the genotyped universe, parallel by chromosome.
# Inputs (registered in config_inputs.py): locus table (argv1), RefSeq curated (NM_ only), UCSC cpgIslandExt.
# Output: locus_annotation_dist.csv (chrom,start_0based,end_1based,TSS_dist,UTR5_dist,cpgi_distance_bp)
# TSS/UTR method identical to 02b; CpG-island distance = max(0, island_start-end, start-island_end) to nearest island.
import sys,os,numpy as np,pandas as pd
from multiprocessing import Pool
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","config")); from config_inputs import INPUTS
def gap(s,e,a,z): return np.maximum(0,np.maximum(a-e,s-z)).min() if len(a) else np.inf
def work(args):
    c,s,e,rc,tss,u0,u1,ic=args
    T=np.sort(tss); j=np.searchsorted(T,s)
    if len(T): dt=np.minimum(np.abs(s-T[np.clip(j-1,0,len(T)-1)]),np.abs(T[np.clip(j,0,len(T)-1)]-e))
    else: dt=np.full(len(s),np.inf)
    ok=u1>u0; a=u0[ok]; z=u1[ok]
    du=np.array([gap(s[i],e[i],a,z) for i in range(len(s))]); dc=np.array([gap(s[i],e[i],ic[0],ic[1]) for i in range(len(s))])
    return c,dt,du,dc
def main(loc_path,out_dir,nproc=16):
    g=pd.read_csv(loc_path,sep=chr(9),usecols=["chrom","start_0based","end_1based"]).drop_duplicates().reset_index(drop=True)
    r=pd.read_csv(INPUTS["refseq_curated"]["path"],sep=chr(9),header=None,usecols=[1,2,3,4,5,6,7],names=["nm","c","st","ts","te","cs","ce"]); r=r[r.nm.str.startswith("NM_")]
    plus=(r.st.values=="+"); r["tss"]=np.where(plus,r.ts,r.te); r["u0"]=np.where(plus,r.ts,r.ce); r["u1"]=np.where(plus,r.cs,r.te)
    ci=pd.read_csv(INPUTS["cpg_islands"]["path"],sep=chr(9),header=None,usecols=[1,2,3],names=["c","s","e"])
    jobs=[];idx={}
    for c,k in g.groupby("chrom").groups.items():
        k=np.asarray(list(k)); idx[c]=k; q=r[r.c==c]; w=ci[ci.c==c]
        jobs.append((c,g.start_0based.values[k],g.end_1based.values[k],None,q.tss.values,q.u0.values,q.u1.values,(w.s.values,w.e.values)))
    dt=np.full(len(g),np.inf); du=dt.copy(); dc=dt.copy()
    with Pool(nproc) as p:
        for c,a,b,d in p.imap_unordered(work,jobs): dt[idx[c]]=a; du[idx[c]]=b; dc[idx[c]]=d
    g["TSS_dist"]=dt; g["UTR5_dist"]=du; g["cpgi_distance_bp"]=dc
    os.makedirs(out_dir,exist_ok=True); g.to_csv(os.path.join(out_dir,"locus_annotation_dist.csv"),index=False)
    print(len(g),"TSS<=1kb",int((dt<=1000).sum()),"5UTR<=1kb",int((du<=1000).sum()),"CpGi<=1kb",int((dc<=1000).sum()),flush=True)
if __name__=="__main__": main(sys.argv[1],sys.argv[2])
