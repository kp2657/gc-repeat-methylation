"""Stage 28 (Fig 3): outlier-locus list and one shared-rule window per locus (from the stage 12b long-allele scan).
Reads F23_OUT/locus_packed_map.csv and F23_OUT/scan_long/*.csv; writes F3_HAP/loci_outlier.csv (bed_idx,chrom,start,end) and F3_HAP/windows_long.csv (bed_idx,w_start,w_end,w_ncpg)."""
import os, glob, pandas as pd
F=os.environ["F23_OUT"]; HP=os.environ["F3_HAP"]; os.makedirs(HP,exist_ok=True)
mp=pd.read_csv(F+"/locus_packed_map.csv"); o=mp[mp.outlier.astype(bool)]
o[["bed_idx","chrom","start","end"]].to_csv(HP+"/loci_outlier.csv",index=False)
S=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(F+"/scan_long/*.csv")) if os.path.getsize(f)>2])
S=S[S.status=="ok"].dropna(subset=["w_start","w_end"])
S=S[S.bed_idx.isin(o.bed_idx)]
S[["bed_idx","w_start","w_end","w_ncpg"]].astype({"w_start":int,"w_end":int}).to_csv(HP+"/windows_long.csv",index=False)
print("outlier loci",len(o),"with window",len(S))
