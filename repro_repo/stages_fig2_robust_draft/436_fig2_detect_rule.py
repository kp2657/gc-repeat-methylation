"""436: Fig 2 detection rule (stated, regenerable): autosomal, permutation P<0.05 (permscan_final), at least 4 distinct allele lengths in the region (n_len_e from the eta2 tables). Writes fig2_detected_rule_INTERNAL.csv."""
import os,glob,pandas as pd
H=os.path.dirname(os.path.abspath(__file__))+"/";C=H+"outputs/cpg_all/"
pm=pd.read_csv(C+"permscan_final_INTERNAL.csv")
E=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(H+"outputs/run_2026-12-01/eta226f_s*_INTERNAL.csv"))]).drop_duplicates("idx")[["idx","n_len_e"]]
fl=pd.read_csv(H+"outputs/fig1/variable_repeat_flags.csv");ch=dict(zip(fl.bed_idx,fl.chrom))
m=pm.merge(E,on="idx",how="left");m["chrom"]=m.idx.map(ch)
d=m[(m.p_perm<0.05)&(m.n_len_e>=4)&~m.chrom.isin(["chrX","chrY","chrM"])]
wl=set(pd.read_csv(C+"fig2_newvar_idx_INTERNAL.csv").idx);d=d[d.idx.isin(wl)]
d[["idx"]].sort_values("idx").to_csv(C+"fig2_detected_rule_INTERNAL.csv",index=False);print("detected",len(d))
