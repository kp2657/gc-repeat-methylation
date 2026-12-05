import os,sys; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT,THRESH,MINFAR
# 01: outlier calls on the 12,031 loci with >= 1000 alleles (All of Us long-read, 1,500 genomes stage-1 TRGT alleles).
# MINFAR (config): an outlier call also needs >= MINFAR alleles in the far group (alleles beyond the largest gap for the gap rule; alleles >= THRESH x p90 for the ratio rule). 2026-12-02.
# Outlier = (longest allele >= 5x the 90th percentile of allele length) OR (largest empty gap above the median >= 5x bulk spread),
# bulk spread = max(IQR, motif length); gap = largest difference between adjacent distinct allele lengths above the median. Lengths in bp.
# Exactly the two rules drawn in Figure 1 (panel B schematic). Writes fig1/outlier_calls_v4.csv.
import os,numpy as np,pandas as pd
H=os.path.expanduser("~"); C=OUT; P=IN+"trgt_parsed/"
Lg=np.load(P+"long_len_loci_major.npy",mmap_mode="r"); Sh=np.load(P+"short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]
mlen=np.array([len(b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0]) for b in bed])
fin=pd.read_csv(IN+"final_outlier_calls.csv")   # per-locus idx list + legacy metrics (input)
rows=[]
for j in fin.idx.values:
    a=np.concatenate([np.asarray(Lg[j],float),np.asarray(Sh[j],float)]); a=a[np.isfinite(a)&(a>0)]
    if len(a)<1000: rows.append((j,np.nan,np.nan,0,0)); continue
    p90=np.percentile(a,90); med=np.median(a); q1,q3=np.percentile(a,[25,75]); sc=max(q3-q1,mlen[j])
    u=np.unique(a[a>med])
    if len(u)<2: gmax=0.0; bnd=np.inf
    else:
        full=np.concatenate([[med],u]); dg=np.diff(full); kk=int(np.argmax(dg)); gmax=dg[kk]; bnd=full[kk+1]
    gap=gmax/sc
    rows.append((j,a.max()/p90,gap,int((a>=bnd).sum()),int((a>=THRESH*p90).sum())))
g=pd.DataFrame(rows,columns=["idx","r_p90","gap_up","nfar_gap","nfar_ratio"])
print("max |r_p90 - legacy|",float(np.nanmax(np.abs(g.r_p90.values-fin.r_p90.values))),"n nan",int(g.r_p90.isna().sum()))
g["ratio_rule_nomin"]=g.r_p90>=THRESH; g["gap_rule_nomin"]=g.gap_up>=THRESH; g["outlier_nomin"]=g.ratio_rule_nomin|g.gap_rule_nomin
g["ratio_rule"]=g.ratio_rule_nomin&(g.nfar_ratio>=MINFAR); g["gap_rule"]=g.gap_rule_nomin&(g.nfar_gap>=MINFAR); g["outlier"]=g.ratio_rule|g.gap_rule
g.to_csv(C+"fig1/outlier_calls_v4.csv",index=False); print(g[["ratio_rule_nomin","gap_rule_nomin","outlier_nomin","ratio_rule","gap_rule","outlier"]].sum().to_dict(),len(g))