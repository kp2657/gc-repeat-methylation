"""Fig 2/3 stage 10: per-person allele lengths for the 3,423 autosomal variable loci (89,841 numbering).
Inputs (registry only): TRGT arrays a1/a2 (repeat units), screen reference (variable flag, chrom, bed_idx).
Outputs: ~/fig2_run/INTERNAL_sum_len.npy, INTERNAL_long_len.npy (person-level, never in git) and
         tables/locus_length_summary.csv (aggregate, masks counts < 20)."""
import os,sys,numpy as np,pandas as pd
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","config"))
from config_inputs import INPUTS,check_inputs
check_inputs()
A0=INPUTS["trgt_genotype_arrays_dir"]["path"]
SC=pd.read_csv(INPUTS["fig1_screen_supported"]["path"])
SC=SC[SC.n_alleles>0]  # screened set of Fig 1 (89,750)
ch=SC.chrom.astype(str).str.replace("chr","",regex=False)
sel=SC[(SC.variable.astype(bool))&ch.isin([str(i) for i in range(1,23)])].copy()
print("autosomal variable loci",len(sel)); assert len(sel)==3423
idx=sel.bed_idx.values.astype(int)
a1=np.load(A0+"/a1.npy",mmap_mode="r"); a2=np.load(A0+"/a2.npy",mmap_mode="r")
X1=np.asarray(a1[idx,:]); X2=np.asarray(a2[idx,:])
print("min/max a1",X1.min(),X1.max(),"min/max a2",X2.min(),X2.max())
for v in sorted(set([X1.min(),X2.min(),0,-1])): print("count a1==%d"%v,int((X1==v).sum()),"a2==%d"%v,int((X2==v).sum()))
miss=(X1<0)|(X2<0)  # only -1 is the no-call code; 0 is a real allele length (a1 and a2 zero counts differ, so 0 is not a sentinel)
S=np.where(miss,-1,X1+X2).astype(np.int32); Lg=np.where(miss,-1,np.maximum(X1,X2)).astype(np.int32)
out=os.path.expanduser("~/fig2_run/"); os.makedirs(out,exist_ok=True)
np.save(out+"INTERNAL_sum_len.npy",S); np.save(out+"INTERNAL_long_len.npy",Lg)
sel[["bed_idx","chrom","start"]].to_csv(out+"autosomal_variable_loci.csv",index=False)
n=(~miss).sum(1)
T=pd.DataFrame(dict(bed_idx=idx,chrom=sel.chrom.values,start=sel.start.values,n_genotyped=n,
  median_long=[int(np.median(Lg[i][~miss[i]])) if n[i]>=20 else -1 for i in range(len(idx))]))
T.loc[T.n_genotyped<20,"n_genotyped"]=-1
os.makedirs(os.path.dirname(os.path.abspath(__file__))+"/tables",exist_ok=True)
T.to_csv(os.path.dirname(os.path.abspath(__file__))+"/tables/locus_length_summary.csv",index=False)
print("done; persons",S.shape[1],"loci with n<20:",int((n<20).sum()))
