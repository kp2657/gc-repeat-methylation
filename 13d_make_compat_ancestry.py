# Per-ancestry table used by Fig 2 (14k): derived from 13c output (LOCI=all OUTNAME=allele_anc_all_cr2.csv).
# (1) z -> normal-equivalent of the t(df) statistic, capped at |z|=38; se = |beta|/|z|; rng = p95-p05 length (>=1e-9).
# (2) drop the (idx, anc) fits listed in allele_anc_compat_excluded.csv (singleton-driven fits; the original selection rule was not recorded, list frozen 2026-11-25).
import os,numpy as np,pandas as pd
from scipy.stats import norm,t as td
B=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/fig1/')
A=pd.read_csv(B+'allele_anc_all_cr2.csv'); ex=pd.read_csv(B+'allele_anc_compat_excluded.csv')
A=A[~A.set_index(['idx','anc']).index.isin(ex.set_index(['idx','anc']).index)].copy()
z=np.sign(A.z)*norm.isf(td.sf(np.abs(A.z),A.df)); A['z']=np.clip(z,-38,38); A['se']=np.where(A.z.abs()>1e-10,A.beta.abs()/A.z.abs().clip(lower=1e-300),A.se)  # degenerate (z~0) fits keep the original se
A['rng']=(A.len_p95-A.len_p05).clip(lower=1e-9)
A.to_csv(B+'allele_anc_all_cr2_compat.csv',index=False); print(len(A))
