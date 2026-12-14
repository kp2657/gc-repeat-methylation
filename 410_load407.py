"""410: robust loader for the 407 shard files (rows are positional; header may be short if a shard's first locus was skipped)."""
import csv,glob,os
import pandas as pd
COLS=["idx","chrom","status","nperm","p","stat","null_max","rule","ncpg","wlo","whi","q","k","exp","nR","nhap","sec"]
def load407(C="/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/cpg_all/"):
    rows=[];other=[]
    for f in sorted(glob.glob(C+"fs407_s*_INTERNAL.csv")):
        for i,r in enumerate(csv.reader(open(f))):
            if i==0 or not r or r[0]=="idx":continue
            if len(r)==17 and r[2]=="ok":rows.append(r)
            else:other.append((int(r[0]),r[2] if len(r)>2 else "?"))
    d=pd.DataFrame(rows,columns=COLS)
    for c in ("idx","nperm","ncpg","k","nR","nhap"):d[c]=pd.to_numeric(d[c],errors="coerce")
    for c in ("p","stat","null_max","wlo","whi","q","exp","sec"):d[c]=pd.to_numeric(d[c],errors="coerce")
    return d,other
