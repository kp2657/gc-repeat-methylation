
import os,sys,numpy as np,pandas as pd
P=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");O=P+"outputs/";R=O+"run_2026-12-01/"
src=open(P+"170f_region_mixed_cov.py").read().split("def one(j):")[0]
os.environ["LOCI"]="583";os.environ["SHARD"]="0";os.environ["NSH"]="1";os.environ["OUTN"]="diag"
exec(src,globals())
z=np.load(O+"cpg_all/paired_rows/phase.npz");loci=z["loci"];conc=z["conc"];lhap=z["lhap"]
d=pd.read_csv(R+"missed_vs_recovered_paired_INTERNAL.csv")
rows=[]
for rec,grp in [(False,d[~d.rec].idx[:25]),(True,d[d.rec].idx[:25])]:
    for j in grp:
        j=int(j)
        w=np.where(loci==j)[0]
        if len(w)==0: continue
        k=int(w[0]);ix,X,Y=b.build_XY(j);pos={int(p):i for i,p in enumerate(ix)}
        pset=[int(p) for p in np.where(conc[k])[0] if int(p) in pos]
        if len(pset)<20: continue
        ag=np.mean([X[pos[p]][lhap[k,p]-1]>X[pos[p]][2-lhap[k,p]] for p in pset])
        rows.append((j,rec,len(pset),round(float(ag),3)))
t=pd.DataFrame(rows,columns=["idx","rec","n","agree"]);t.to_csv(R+"hap_assignment_agreement_INTERNAL.csv",index=False)
print(t.groupby("rec")["agree"].describe()[["count","25%","50%","75%"]].round(3).to_string())
