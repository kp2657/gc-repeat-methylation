#!/usr/bin/env python3
"""Stage 00r (single screen with the ROBUST variable rule, fig1_rules_robust2; otherwise identical to 00_fig1_screen.py).
Stage 00 (single screen): apply the Fig 1 variable and outlier rules (fig1_rules.py) to every genotyped repeat, alleles pooled over all persons.
Usage: python 00_fig1_screen.py A0_DIR BED OUT_CSV [NPROC]   (A0_DIR from A0_parse_trgt.py; BED = the TRGT BED used for genotyping; row order must match)
Writes one row per locus. Aggregate only."""
import os,sys,numpy as np,pandas as pd
from multiprocessing import Pool
HERE=os.path.dirname(os.path.abspath(__file__))+"/";sys.path.insert(0,HERE)
import fig1_rules_robust2 as F  # robust-spread variable rule, no tail branch (decided 2026-12-16)
A0,BED,OUTCSV=sys.argv[1],sys.argv[2],sys.argv[3]
NPROC=int(sys.argv[4]) if len(sys.argv)>4 else 12
bed=[l.rstrip("\n").split("\t") for l in open(BED)]
mlen=np.array([len(b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0]) for b in bed])
a1=np.load(A0+"/a1.npy",mmap_mode="r");a2=np.load(A0+"/a2.npy",mmap_mode="r")
assert a1.shape[0]==len(bed),(a1.shape,len(bed))
def work(r):
    lo,hi=r;out=[]
    for j in range(lo,hi):
        a=np.concatenate([np.asarray(a1[j],float),np.asarray(a2[j],float)]);a=a[a>0]
        v,sd,fr,ns=F.variable(a,mlen[j]);o,ra,g=F.outlier(a,mlen[j])
        out.append((j,len(a),v,sd,fr,ns,o,ra,g))
    return out
if __name__=="__main__":
    n=len(bed);ch=[(i,min(i+500,n)) for i in range(0,n,500)]
    rows=[]
    with Pool(NPROC) as p:
        for k,o in enumerate(p.imap(work,ch)):
            rows+=o
            if k%20==0: print(k,len(ch),flush=True)
    d=pd.DataFrame(rows,columns=["bed_idx","n_alleles","variable","sd_units","tukey_frac","n_support","outlier","ratio","gap"])
    d.insert(1,"chrom",[b[0] for b in bed]);d.insert(2,"start",[int(b[1]) for b in bed]);d.insert(3,"motif_len",mlen)
    d.to_csv(OUTCSV,index=False)
    print("loci",len(d),"with data",int((d.n_alleles>=F.MINALLELES).sum()),"variable",int(d.variable.sum()),"outlier",int(d.outlier.sum()),"both",int((d.variable&d.outlier).sum()))
