"""00c: one-sided vs two-sided outlier rule on the 12,034 loci genotyped in all persons. Writes outputs/fig1/two_sided_dryrun_12034.csv."""
import os,sys,numpy as np,pandas as pd
HERE=os.path.dirname(os.path.abspath(__file__))+"/";sys.path.insert(0,HERE)
from config import IN,OUT
import fig1_rules as F
P=IN+"trgt_parsed/";Lg=np.load(P+"long_len_loci_major.npy",mmap_mode="r");Sh=np.load(P+"short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]
mlen=np.array([len(b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0]) for b in bed])
rows=[]
for j in range(len(bed)):
    a=np.concatenate([np.asarray(Lg[j],float),np.asarray(Sh[j],float)]);rows.append((j,)+F.outlier2(a,mlen[j]))
d=pd.DataFrame(rows,columns=["bed_idx","upper","lower","ratio_up","ratio_low","r_up","r_low","gap_up","gap_low"])
d.to_csv(OUT+"fig1/two_sided_dryrun_12034.csv",index=False)
v=pd.read_csv(OUT+"fig1/new_rules_dryrun_12034.csv").variable_new.values
print("upper",int(d.upper.sum()),"lower",int(d.lower.sum()),"lower only",int((d.lower&~d.upper).sum()),"either",int((d.lower|d.upper).sum()),"both",int((d.lower&d.upper).sum()))
print("lower ratio only",int(d.ratio_low.sum()),"lower gap only",int(((d.gap_low>=5)).sum()))
print("either and variable_new",int(((d.lower|d.upper)&v).sum()),"either not variable",int(((d.lower|d.upper)&~v).sum()),"lower-only not variable",int((d.lower&~d.upper&~v).sum()))
