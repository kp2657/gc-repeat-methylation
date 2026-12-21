"""00b: dry run of the new single-screen rules on the 12,034 loci already genotyped in all long-read persons. Writes outputs/fig1/new_rules_dryrun_12034.csv (aggregate flags per locus)."""
import os,sys,numpy as np,pandas as pd
HERE=os.path.dirname(os.path.abspath(__file__))+"/";sys.path.insert(0,HERE)
from config import IN,OUT
import fig1_rules as F
P=IN+"trgt_parsed/";Lg=np.load(P+"long_len_loci_major.npy",mmap_mode="r");Sh=np.load(P+"short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]
mlen=np.array([len(b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0]) for b in bed])
rows=[]
for j in range(len(bed)):
    a=np.concatenate([np.asarray(Lg[j],float),np.asarray(Sh[j],float)])
    v,sd,fr,ns=F.variable(a,mlen[j]);o,r,g=F.outlier(a,mlen[j]);rows.append((j,v,sd,fr,ns,o,r,g))
d=pd.DataFrame(rows,columns=["bed_idx","variable_new","sd_units","tukey_frac","n_supported_lengths","outlier_new","ratio_p90","gap_over_spread"])
os.makedirs(OUT+"fig1",exist_ok=True);d.to_csv(OUT+"fig1/new_rules_dryrun_12034.csv",index=False)
old=pd.read_csv(OUT+"fig1/variable_repeat_flags.csv");oc=pd.read_csv(OUT+"fig1/outlier_calls_v4.csv")
print("new variable",int(d.variable_new.sum()),"old variable",int(old.variable.sum()),"both",int((d.variable_new.values&old.variable.astype(bool).values).sum()))
print("new outlier",int(d.outlier_new.sum()),"outlier among variable_new",int((d.outlier_new&d.variable_new).sum()),"outlier not variable_new",int((d.outlier_new&~d.variable_new).sum()))
print("old outlier cols",oc.columns.tolist()[:8],len(oc))
