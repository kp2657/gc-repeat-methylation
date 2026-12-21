"""Bridge: derive the tables the Fig 2 composer reads from the 433/434 outputs (no typed numbers)."""
import os,pandas as pd
H=os.path.dirname(os.path.abspath(__file__))+"/";C=H+"outputs/cpg_all/"
r=pd.read_csv(C+"fig2_rep_by_eta_loci_rebuilt_INTERNAL.csv")
fin=pd.read_csv(C+"fig2_final_set_relaxed_rebuilt_INTERNAL.csv")
fin.to_csv(C+"fig2_final_set_v564_INTERNAL.csv",index=False)
r[r.eta2p>=0.10][["idx","rep"]].to_csv(C+"fig2_rep4_v564_INTERNAL.csv",index=False)
print("final",len(fin),"substantial",int((r.eta2p>=0.10).sum()))
