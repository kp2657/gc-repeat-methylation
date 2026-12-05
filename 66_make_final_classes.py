# Final step-off / graded rule (agreed 2026-11-25). Input: rep_eqw_v1.csv from 65_eqw.py (equal-weight constrained logistic fit per replicated locus).
# well fit = R2 (equal weight) >= 0.5 and SNR >= 3; step-off = well fit and concentration >= 4; graded = well fit and concentration < 4; else unclassified.
import os,numpy as np,pandas as pd
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); B=HERE+'outputs/fig1/'
E=pd.read_csv(B+'rep_eqw_v1.csv')
E['fit_ok']=(E.r2u>=0.5)&(E.snru>=3)
E['cls']=np.where(E.fit_ok&(E.conc>=4),'step_off',np.where(E.fit_ok,'graded','unclassified'))
E['dir']=np.where(E.eff_m>0,'up','down')
E.to_csv(B+'rep_step_graded_final.csv',index=False); print(E.cls.value_counts().to_dict())
