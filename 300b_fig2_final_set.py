"""300b: Fig 2 final set (357). Inputs: two_way_w{0,1,2}_INTERNAL.csv (+ two_way_x*_INTERNAL.csv reruns from 300_two_way_snpfilter.py) in ~/ ; outputs/cpg_all/fig2_rep4_INTERNAL.csv.
Criterion (fixed before the scan; beta-retention rule dropped 2026-12-08): coding 'sum', repeat effect given lead SNP keeps sign and |t|>=5.
Final = independent AND ancestry-replicated (rep4). Writes outputs/cpg_all/fig2_final_set_independent_INTERNAL.csv."""
import glob,os,numpy as np,pandas as pd
H=os.path.expanduser("~/");C=os.path.dirname(os.path.abspath(__file__))+"/outputs/cpg_all/"
D=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(H+"two_way_w*_INTERNAL.csv"))+sorted(glob.glob(H+"two_way_x*_INTERNAL.csv"))])
S=D[D.coding=="sum"].drop_duplicates("idx",keep="last").copy()
S["ind"]=(np.sign(S.rep_b_given_snp)==np.sign(S.rep_b_marg))&(S.rep_t_given_snp.abs()>=5)
r4=pd.read_csv(C+"fig2_rep4_INTERNAL.csv");R=set(r4[r4.rep].idx)
E=pd.read_csv(C+"fig2_eta10_replicated_INTERNAL.csv")
N=S[S.ind&S.idx.isin(R)][["idx","k","rep_t_given_snp","rep_b_given_snp","rep_b_marg","r_rep_snp"]].merge(E,on="idx",how="left")
N.to_csv(C+"fig2_final_set_independent_INTERNAL.csv",index=False)
S.to_csv(H+"fig2_independent_INTERNAL.csv",index=False)
print("scored",len(S),"independent",int(S.ind.sum()),"replicated scored",int(S.idx.isin(R).sum()),"final",len(N))
