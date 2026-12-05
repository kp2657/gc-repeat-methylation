import os,sys,numpy as np,pandas as pd
L=open(os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/269a_fig2_HK_features.py")).read().split(chr(10))
k=[i for i,l in enumerate(L) if l.startswith("g=ass.idx.isin")][0]
exec(chr(10).join(L[:k]))
mot=a2.CanonicalMotif.fillna("NA").values
g=ass.idx.isin(fin.idx).values;cnt=pd.Series(mot[ok]).value_counts();keep=[m for m,n in cnt.items() if n>=0.01*len(ass) and m!="NA"]
rows=[]
for m in keep:
    x=(mot==m)&ok;A=int((g&x).sum());B=int((g&~x).sum());Cc=int((~g&x).sum());Dd=int((~g&~x).sum())
    o,p=fisher_exact([[A,B],[Cc,Dd]]);orr=(A+.5)*(Dd+.5)/((B+.5)*(Cc+.5));se=np.sqrt(1/(A+.5)+1/(B+.5)+1/(Cc+.5)+1/(Dd+.5))
    rows.append(dict(feature=m,k_group=A,pct_group=100*A/g.sum(),k_other=Cc,pct_other=100*Cc/(~g).sum(),OR=orr,lo=orr*np.exp(-1.96*se),hi=orr*np.exp(1.96*se),p=p))
from statsmodels.stats.multitest import multipletests
d=pd.DataFrame(rows);d["q"]=multipletests(d.p,method="fdr_bh")[1];d=d.sort_values("pct_other",ascending=False)
d.to_csv(C+"fig2_HK_motif_INTERNAL.csv",index=False);print(len(d),"motifs");print(d[["feature","pct_group","pct_other","OR","q"]].round(2).to_string())
