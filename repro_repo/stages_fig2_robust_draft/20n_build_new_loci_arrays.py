#!/usr/bin/env python3
"""Per-haplotag arrays (persons x 1,651 new loci) from the new-loci scanner rows; same layout as 20_build_cohort_arrays.py + 21b (old 12,034 loci).
Person order = persons_scanned_manifest.tsv (12,081 persons, same as old arrays). Rows come from pilot/new_methyl/full_shard{0,1,2}/rows/<p>.tsv.gz.
Output ~/cohort_new/arrays/{n,l,m,c}{0,1,2}.npy ; NaN/-1 (l: NaN, others: -1) = no reads."""
import os,sys,numpy as np,pandas as pd,time,glob
from multiprocessing import Pool
R=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/")
A=os.path.expanduser("~/cohort_new/arrays"); os.makedirs(A,exist_ok=True)
P=[l.split("\t")[0] for l in open(R+"pilot/results/full_v2/persons_scanned_manifest.tsv").read().split("\n")[1:] if l.strip()]
SRC={}
for s in (0,1,2):
    for f in os.listdir(R+"pilot/new_methyl/full_shard%d/rows"%s): SRC[f.split(".")[0]]=R+"pilot/new_methyl/full_shard%d/rows/"%s+f
L=1651
COLS=["n0","l0","m0","c0","n1","l1","m1","c1","n2","l2","m2","c2"]
def work(rng):
    mm={c:np.load(A+"/%s.npy"%c,mmap_mode="r+") for c in COLS}; bad=[]
    for pi in range(*rng):
        f=SRC.get(P[pi])
        if f is None: bad.append((P[pi],"missing")); continue
        try:
            df=pd.read_csv(f,sep="\t",usecols=["locus_i"]+COLS); li=df["locus_i"].values
            for c in COLS: mm[c][pi,li]=df[c].values
        except Exception as e: bad.append((P[pi],str(e)[:80]))
    for c in COLS: mm[c].flush()
    return bad
if __name__=="__main__":
    t=time.time(); NP=len(P)
    for c in COLS:
        dt=np.float32 if c[0]=="l" else np.int32
        m=np.lib.format.open_memmap(A+"/%s.npy"%c,mode="w+",dtype=dt,shape=(NP,L)); m[:]=np.nan if c[0]=="l" else 0; m.flush(); del m
    chunks=[(i,min(i+200,NP)) for i in range(0,NP,200)]; bad=[]
    with Pool(8) as p:
        for k,b in enumerate(p.imap_unordered(work,chunks)):
            bad+=b; open(A+"/progress.txt","w").write("%d/%d %ds bad=%d\n"%(k,len(chunks),time.time()-t,len(bad)))
    open(A+"/progress.txt","w").write("DONE %d persons %ds bad=%d %s\n"%(NP,time.time()-t,len(bad),bad[:3]))
