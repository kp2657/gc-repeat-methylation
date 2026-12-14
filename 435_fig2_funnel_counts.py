"""435: Fig 2 funnel counts computed from tables (no typed numbers). Writes outputs/cpg_all/fig2_funnel_counts_relaxed_INTERNAL.csv."""
import os,pandas as pd
H=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");C=H+"outputs/cpg_all/"
v=pd.read_csv(H+"outputs/fig1/variable_repeat_flags.csv");nv=int((v.variable.astype(bool)&~v.chrom.isin(["chrX","chrY","chrM"])).sum())
R=pd.read_csv(C+"fig2_rep_by_eta_loci_rebuilt_INTERNAL.csv");hi=R[R.eta2p>=0.10]
S=pd.read_csv(C+"fig2_susie_final_relaxed2_rebuilt_INTERNAL.csv")
rows=[("variable",nv),("detected",len(R)),("substantial",len(hi)),("testable",int((hi.nanc>=3).sum())),("replicated",int(hi.rep.astype(bool).sum())),("susie_pass",int((S.replicated.astype(bool)&S.susie_pass).sum())),("final",int(S.final.sum()))]
pd.DataFrame(rows,columns=["step","n"]).to_csv(C+"fig2_funnel_counts_relaxed_INTERNAL.csv",index=False);print(rows)
