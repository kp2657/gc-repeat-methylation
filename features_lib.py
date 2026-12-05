# Outlier feature enrichment (ORs) + class-within-1kb for the outlier set. LABEL = union calls (v3 = new 10x gap) or OLD (validation).
import os,json,numpy as np,pandas as pd
C=OUT
m=pd.read_pickle(IN+"merged_catalog2.pkl"); d=pd.read_csv(IN+"str_dist_raw_all.csv")
def features(m,d):
    di=d.iloc[m.idx.values].reset_index(drop=True)
    isl=(di["island"].values<=1000); tss=(di["TSS"].values<=1000); utr=(di["5' UTR"].values<=1000)
    F={"Trinucleotide motif":m.MotifSize.values==3,"CCG motif":(m.CanonicalMotif.values=="CCG"),"Dinucleotide motif":m.MotifSize.values==2,
       "Reference length <= 15 bp":m.ReferenceRegionSize.values<=15,"No RepeatMasker overlap":m.RepeatMaskerIntervals.isna().values,
       "CpG island within 1 kb":isl,"TSS within 1 kb":tss,"5' UTR or CDS":m.GencodeGeneRegion.isin(["5' UTR","CDS"]).values,
       "Intergenic":(m.GencodeGeneRegion.values=="intergenic"),"Pure repeat":(m.ReferenceRepeatPurity.values>=1.0)}
    return F,isl,tss,utr
def enrich(F,y):
    rows=[]
    for k,x in F.items():
        a=(x&y).sum(); b=(x&~y).sum(); c=(~x&y).sum(); e=(~x&~y).sum(); OR=(a*e)/(b*c); se=np.sqrt(1/a+1/b+1/c+1/e)
        rows.append(dict(feature=k,n=int(x.sum()),pct_outlier=round(100*a/x.sum(),1),OR=round(OR,2),lo=round(np.exp(np.log(OR)-1.96*se),2),hi=round(np.exp(np.log(OR)+1.96*se),2)))
    return pd.DataFrame(rows)
def classes(m,isl,tss,utr,y):
    gen=(m.GencodeGeneRegion.values!="intergenic")
    c={"promoter + island":tss&isl,"promoter only (TSS)":tss&~isl,"island only":isl&~tss,"5' UTR only":utr&~tss&~isl,
       "genic, no feature within 1 kb":gen&~tss&~isl&~utr,"intergenic, no feature within 1 kb":~gen&~tss&~isl&~utr}
    return {k:int((v&y).sum()) for k,v in c.items()},int(y.sum())
