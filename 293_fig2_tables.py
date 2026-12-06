# 293 Fig 2 funnel tables rebuilt from source outputs (replaces hand-run kernel cells).
# Writes <name>_rebuilt_INTERNAL.csv and prints a comparison with the existing tables. Originals are never overwritten here.
import os,glob,numpy as np,pandas as pd
from statsmodels.stats.multitest import multipletests
PIP=0.95   # SuSiE repeat PIP threshold (Fig 2 final set)
H=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");C=H+"outputs/cpg_all/";D=H+"outputs/run_2026-12-01/"
NMIN=int(os.environ.get("NMIN","100"));NCOL=os.environ.get("NCOL","n")   # ancslope4 (script 266): n_k = alleles (haplotypes) with a region mean in ancestry k; np_k = distinct persons.
# The existing fig2_rep4 (730 testable / 692 replicated) is reproduced with n_k>=100, i.e. >=100 ALLELES per ancestry (np_k>=100 gives 729).
# 266 itself fits a slope only if an ancestry has >=30 alleles from >=10 persons.;PIP=0.95
t=pd.read_csv(D+"taxonomy_final218_INTERNAL.csv").merge(pd.read_csv(D+"ndistinct_all_INTERNAL.csv")[["idx","nd"]],on="idx")
var=t[t.nd>=4];ass=var  # 2026-12-06: assessable (nlen>=4) step dropped; detection already needs >=4 lengths in the window
P=pd.read_csv(C+"permscan_final_INTERNAL.csv").drop_duplicates("idx")
E=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(D+"eta226f_s*_INTERNAL.csv"))]).drop_duplicates("idx")
# detected: permutation p<0.05 AND >=4 length levels (with >3 haplotypes) inside the permscan window (n_len_e from 226f)
det=P[P.idx.isin(ass.idx)&(P.p_perm<0.05)&P.idx.isin(E[E.n_len_e>=4].idx)]
eta=E[E.idx.isin(det.idx)&(E.eta2p>=0.10)&(E.eta_p<0.05)]
A=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(C+"ancslope4_s*_INTERNAL.csv"))]).drop_duplicates("idx")
A=A[A.idx.isin(eta.idx)].merge(P[["idx","sign"]],on="idx").reset_index(drop=True);A["dsign"]=np.sign(A.sign).astype(int)
T=np.column_stack([((A["%s_%d"%(NCOL,k)].fillna(0)>=NMIN)&np.isfinite(A["se_%d"%k])).values for k in range(5)])
Z=np.column_stack([A["z_%d"%k].values for k in range(5)]);B=np.column_stack([A["beta_%d"%k].values for k in range(5)]);S=np.column_stack([A["se_%d"%k].values for k in range(5)])
A["ntested"]=T.sum(1)
w=np.where(T,1/S**2,0);mb=np.nansum(np.where(T,B,0)*w,1)/w.sum(1);ms=1/np.sqrt(w.sum(1));A["mb"]=mb;A["mz"]=mb/ms
same=np.all(~T|(np.sign(Z)==A.dsign.values[:,None]),1)
tst=A.ntested>=2;A=A[tst].copy();same=same[tst.values]
from scipy.stats import norm
A["mp"]=2*norm.sf(np.abs(A.mz));A["mq"]=multipletests(A.mp,method="fdr_bh")[1]
A["rep"]=same&(A.mq<0.05)&(np.sign(A.mb)==A.dsign)
# SuSiE repeat PIP = best of the linear pass (108b4 -> susie_f2/) and the step-coding pass (108c4 -> susie_step_f2/)
_l=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(C+"susie_f2/susie_w*.csv"))]).drop_duplicates("idx",keep="last")   # latest run per locus
_s=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(C+"susie_step_f2/step_w*.csv"))]).drop_duplicates("idx",keep="last")
S2=_l[["idx","pip_rep"]].merge(_s[["idx","pip_rep"]],on="idx",how="left",suffixes=("_lin","_step"))
S2["pip_rep"]=S2[["pip_rep_lin","pip_rep_step"]].max(1)
print("replicated loci without a SuSiE result:",sorted(set(A[A.rep].idx)-set(S2.idx)))
fin=S2[S2.idx.isin(A[A.rep].idx)&(S2.pip_rep>PIP)]
out={"fig2_funnel_detected":det[["idx"]],"fig2_funnel_etaset":eta,"fig2_rep4":A,"fig2_final_set":fin}
for k,v in out.items(): v.to_csv(C+k+"_rebuilt_INTERNAL.csv",index=False)
def cmp(name,new,col=None):
    old=pd.read_csv(C+name+"_INTERNAL.csv")
    o=set(old[old[col]==True].idx) if col else set(old.idx);n=set(new[new[col]==True].idx) if col else set(new.idx)
    print("%-24s old %5d new %5d | only old %d only new %d | %s"%(name+("."+col if col else ""),len(o),len(n),len(o-n),len(n-o),"IDENTICAL" if o==n else "DIFFER"))
print("variable",len(var),"assessable",len(ass))
cmp("fig2_funnel_detected",det);cmp("fig2_funnel_etaset",eta);cmp("fig2_rep4",A);cmp("fig2_rep4",A,"rep");cmp("fig2_final_set",fin)

