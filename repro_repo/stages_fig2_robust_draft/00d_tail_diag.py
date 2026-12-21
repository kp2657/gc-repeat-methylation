"""00d: are lower-tail (and upper ratio-only) calls natural tails or true outliers? Per class: far-allele count/fraction, contiguity of far alleles with the bulk, and median length. Output: outputs/fig1/tail_diag_12034.csv + printed summary."""
import os,sys,numpy as np,pandas as pd
HERE=os.path.dirname(os.path.abspath(__file__))+"/";sys.path.insert(0,HERE)
from config import IN,OUT
import fig1_rules as F
P=IN+"trgt_parsed/";Lg=np.load(P+"long_len_loci_major.npy",mmap_mode="r");Sh=np.load(P+"short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]
mlen=np.array([len(b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0]) for b in bed])
d=pd.read_csv(OUT+"fig1/two_sided_dryrun_12034.csv")
def side(a,mlen,sd):
    """far alleles on one side and the empty space separating them from the bulk (in units of bulk spread); bulk = alleles between p10/5.. no: between p10 and p90."""
    p10,p90=np.percentile(a,[10,90]);q1,q3=np.percentile(a,[25,75]);sc=max(q3-q1,mlen)
    if sd>0:far=a[a>=5*p90];edge=p90
    else:far=a[a<=p10/5];edge=p10
    if len(far)==0:return 0,np.nan,np.nan
    # nearest far allele to the bulk edge vs nearest bulk-or-intermediate allele: empty space = distance from the closest far allele to the closest non-far allele
    near=far.min() if sd>0 else far.max()
    mid=a[(a<near)] if sd>0 else a[(a>near)]
    nxt=mid.max() if sd>0 else mid.min()
    return len(far),abs(near-nxt)/sc,len(far)/len(a)
rows=[]
for j in range(len(bed)):
    if not(d.upper[j] or d.lower[j]):continue
    a=np.concatenate([np.asarray(Lg[j],float),np.asarray(Sh[j],float)]);a=a[np.isfinite(a)&(a>0)]
    for sd,flag,gapv in ((1,d.ratio_up[j],d.gap_up[j]),(-1,d.ratio_low[j],d.gap_low[j])):
        if not(flag or gapv>=5):continue
        n,sep,fr=side(a,mlen[j],sd);rows.append((j,"up" if sd>0 else "low",bool(flag),bool(gapv>=5),n,sep,fr,np.median(a)/mlen[j],len(a)))
t=pd.DataFrame(rows,columns=["bed_idx","side","ratio","gap","n_far","sep_over_spread","far_frac","median_units","n_alleles"])
t["cls"]=t.side+np.where(t.ratio&t.gap,"_both",np.where(t.ratio,"_ratio_only","_gap_only"))
t.to_csv(OUT+"fig1/tail_diag_12034.csv",index=False)
g=t.groupby("cls").agg(loci=("bed_idx","size"),med_far=("n_far","median"),frac_far_ge1pct=("far_frac",lambda x:float((x>=0.01).mean())),med_sep=("sep_over_spread","median"),frac_sep_ge2=("sep_over_spread",lambda x:float((x>=2).mean())),med_units=("median_units","median"))
print(g.round(3).to_string())
