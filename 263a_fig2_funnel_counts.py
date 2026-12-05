# 263a_fig2_funnel_counts.py : every Fig 2 funnel count computed from saved tables; writes fig2_funnel_counts_INTERNAL.csv (no hard-coded counts)
import pandas as pd,os
H=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");C=H+"outputs/cpg_all/";D=H+"outputs/run_2026-12-01/"
t=pd.read_csv(D+"taxonomy_final218_INTERNAL.csv");nd=pd.read_csv(D+"ndistinct_all_INTERNAL.csv")
t=t.merge(nd[["idx","nd"]],on="idx");run=t[t.nd>=4]
rows=[("variable",len(run)),("assessable",int((run.nlen>=4).sum()))]
det=pd.read_csv(C+"fig2_funnel_detected_INTERNAL.csv");eta=pd.read_csv(C+"fig2_funnel_etaset_INTERNAL.csv")
rows+=[("detected",len(det)),("substantial",len(eta))]
rep=pd.read_csv(C+"fig2_rep4_INTERNAL.csv");fin=pd.read_csv(C+"fig2_final_set_INTERNAL.csv")
rows+=[("testable",len(rep)),("replicated",int(rep.rep.sum())),("final",len(fin))]
out=pd.DataFrame(rows,columns=["step","n"]);out.to_csv(C+"fig2_funnel_counts_INTERNAL.csv",index=False);print(out.to_string(index=False))
EXPECT={"variable":11258,"assessable":11024,"detected":4494,"substantial":912}
for k,v in EXPECT.items():
    got=int(out.set_index("step").n[k]);print(k,"expected",v,"got",got,"OK" if got==v else "MISMATCH")
