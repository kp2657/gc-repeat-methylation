
import sys,os,warnings;import re as _re;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(HERE);sys.argv=["x","0","16"]
s=open("406r_denovo_best3.py").read();exec(s[:s.index("rng=np.random.default_rng(15)")])
import pandas as pd,numpy as np
bed=[l.rstrip().split("\t") for l in open(IN+"trgt_v2/adv12034.trgt.bed")]
fin=pd.read_csv("outputs/cpg_all/fig2_final_set_relaxed_INTERNAL.csv").idx.astype(int).tolist()
rows=[]
for j in fin:
    try:
        up,hl,A,G,Ll,f=prep3(j);hl=np.asarray(hl,float);hl=hl[np.isfinite(hl)]
        mo=_re.search("MOTIFS=([ACGT,]+)",bed[j][3]);ml=len(mo.group(1).split(",")[0]) if mo else np.nan
        rows.append(dict(idx=j,motif_len=ml,ref_bp=int(bed[j][2])-int(bed[j][1]),n=len(hl),p50=np.median(hl),p99=np.quantile(hl,.99),mx=hl.max()))
    except Exception as e: rows.append(dict(idx=j,err=str(e)[:40]))
    if len(rows)%50==0: pd.DataFrame(rows).to_csv("outputs/cpg_all/fig2_final_lengths_INTERNAL.csv",index=False)
pd.DataFrame(rows).to_csv("outputs/cpg_all/fig2_final_lengths_INTERNAL.csv",index=False);print("DONE")
