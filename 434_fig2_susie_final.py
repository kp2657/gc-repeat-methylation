"""434: Fig 2 SuSiE merge and final set from source outputs (replaces hand-run kernel cells).
Inputs: fig2_susie_final_INTERNAL.csv (older SuSiE run, 748 loci, pip_rep + abs_r), susie_fig2_relax173_s*_INTERNAL.csv (SuSiE on the 172 loci added by the relaxed rules, script 374) and
two_way_relax173_s*_INTERNAL.csv (coding sum: |r| of repeat vs lead SNP), fig2_rep_by_eta_loci_rebuilt_INTERNAL.csv (stage 433).
Rule: susie_pass = repeat PIP > 0.95; near_collinear = |r| > 0.9; final = replicated & susie_pass & not near_collinear (locus with no SuSiE result fails).
Writes *_rebuilt_INTERNAL.csv and prints comparison with the existing tables."""
import os,glob,numpy as np,pandas as pd
H=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");C=H+"outputs/cpg_all/";HH=os.path.expanduser("~/")
PIP=0.95;RMAX=0.9
old=pd.read_csv(C+"fig2_susie_final_INTERNAL.csv")[["k","idx","pip_rep","abs_r"]]
new=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(C+"susie_fig2_relax173_s*_INTERNAL.csv"))])[["k","idx","pip_rep"]]
tw=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(HH+"two_way_relax173_s*_INTERNAL.csv"))]);tw=tw[tw.coding=="sum"]
new=new.merge(tw[["idx","r_rep_snp"]].assign(abs_r=lambda d:d.r_rep_snp.abs())[["idx","abs_r"]].drop_duplicates("idx"),on="idx",how="left")
T=pd.concat([old,new]).drop_duplicates("idx",keep="last")
T["susie_pass"]=T.pip_rep>PIP;T["near_collinear"]=T.abs_r>RMAX;T["final"]=T.susie_pass&~T.near_collinear
T.to_csv(C+"fig2_susie_final_relaxed_rebuilt_INTERNAL.csv",index=False)
ex=pd.read_csv(C+"fig2_susie_final_relaxed_INTERNAL.csv")
m=T.merge(ex,on="idx",suffixes=("","_x"));print("merged table",len(T),"existing",len(ex),"idx equal",set(T.idx)==set(ex.idx),"final agree",float((m.final==m.final_x).mean()),"final",int(T.final.sum()),"vs",int(ex.final.sum()))
R=pd.read_csv(C+"fig2_rep_by_eta_loci_rebuilt_INTERNAL.csv");R=R[R.eta2p>=0.10][["idx","rep"]].rename(columns={"rep":"replicated"})
S=R.merge(T[["idx","susie_pass","near_collinear","abs_r"]],on="idx",how="left")
S["susie_pass"]=S.susie_pass.fillna(False).astype(bool);S["near_collinear"]=S.near_collinear.fillna(False).astype(bool)
S["final"]=S.replicated.astype(bool)&S.susie_pass&~S.near_collinear
S.to_csv(C+"fig2_susie_final_relaxed2_rebuilt_INTERNAL.csv",index=False)
S[S.final][["idx"]].to_csv(C+"fig2_final_set_relaxed_rebuilt_INTERNAL.csv",index=False)
fs=set(pd.read_csv(C+"fig2_final_set_relaxed_INTERNAL.csv").idx)
print("replicated",int(S.replicated.sum()),"susie pass among replicated",int((S.replicated&S.susie_pass).sum()),"near collinear",int((S.replicated&S.susie_pass&S.near_collinear).sum()),"FINAL",int(S.final.sum()),"existing final",len(fs),"identical set",set(S[S.final].idx)==fs)
