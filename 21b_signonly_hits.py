# Re-derive outlier hit flags with the final het rule (sign concordance only; decided 2026-11-25). Input: outlier_methylation_test_v2.csv from 21_outlier_dose_perm_tiers.py.
import os,numpy as np,pandas as pd
B=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/fig1/')
R=pd.read_csv(B+'outlier_methylation_test_v2.csv'); sg=np.sign(R.eff_med)
sig=(R.q_joint<0.05)&(R.eff_med.abs()>0.01)&R.rep_same_sign
R['hit_hf25']=R.hit
R['hit']=sig&R.het_mean.notna()&(np.sign(R.het_mean)==sg)
R.to_csv(B+'outlier_methylation_test_v3_signonly.csv',index=False); print(int(R.hit.sum()))
