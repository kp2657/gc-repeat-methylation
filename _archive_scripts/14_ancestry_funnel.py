# 14: funnel from the variable set to the cross-ancestry consistent set (allele-level model within ancestry, 13/13b), with the paired-test hits tracked alongside.
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT
import numpy as np,pandas as pd,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from figlib import *
GRY="#999999"; SKY="#56B4E9"; BLUE="#0072B2"; BLK="#000000"
oc=pd.read_csv(OUT+"fig1/outlier_calls_v4.csv"); v=pd.read_csv(OUT+"fig1/variable_repeat_flags.csv"); print("outlier_calls_v4 loci",oc.idx.nunique(),"| variable_repeat_flags rows",len(v),"| overlap",len(set(oc.idx)&set(v.idx)) if "idx" in v.columns else "n/a (no idx column: %s)"%list(v.columns)[:6])
d=pd.read_csv(OUT+"fig1/allele_anc_all.csv"); d=d[np.isfinite(d.z)&(d.se>0)]; M=pd.read_csv(OUT+"fig1/allele_anc_meta.csv",index_col=0); th=pd.read_csv(OUT+"fig1/graded_threshold_test.csv"); hits=set(th.idx[th.q_d002<0.05])
S0=set(oc.idx); S1=set(d.idx); S2=set(M.index); s3=M[M.z_m.abs()>=5]; S3=set(s3.index); s4=s3[s3.eff_m.abs()>=0.02]; S4=set(s4.index); s5=s4[s4.k>=3]; S5=set(s5.index); s6=s5[s5.agree]; S6=set(s6.index); s7=s6[s6.I2<0.5]; S7=set(s7.index)
st=[("Variable loci run",S0),("Fit in at least 1 ancestry group",S1),("Fit in at least 2 groups",S2),("Meta-analysis |z| >= 5",S3),("Methylation change >= 0.02 across length range",S4),("Fit in at least 3 groups",S5),("All significant groups same sign",S6),("Strictest: I2 < 0.5 (magnitude consistent)",S7)]
rows=[(n,len(s),len(s&hits)) for n,s in st]; T=pd.DataFrame(rows,columns=["stage","loci","paired_hits"]); T.to_csv(OUT+"fig1/funnel_ancestry_counts.csv",index=False); print(T.to_string(index=False)); print("final == 129:",len(S7))
fig,(a,b)=plt.subplots(1,2,figsize=(7.6,4.3),gridspec_kw=dict(width_ratios=[2.2,1],wspace=0.06)); y=np.arange(len(st))[::-1]; cols=[GRY,GRY,SKY,SKY,SKY,BLUE,BLUE,BLUE]
a.barh(y,T.loci,color=cols,height=0.62,lw=0); mx=T.loci.max()
for yy,n,p in zip(y,T.loci,[None]+list(T.loci[1:]/T.loci[:-1].values)): a.text(n+mx*0.015,yy,("%d"%n)+("" if p is None else "  (%.0f%%)"%(100*p)),va="center",ha="left",fontsize=7)
a.set_yticks(y); a.set_yticklabels([s[0] for s in st],fontsize=7); a.set_xlim(0,mx*1.25); a.set_xlabel("Loci"); a.set_title("Variable repeats, allele-level model within ancestry",loc="left",fontsize=8)
b.barh(y,T.paired_hits,color=cols,height=0.62,lw=0); h=T.paired_hits.max()
for yy,n in zip(y,T.paired_hits): b.text(n+h*0.03,yy,str(n),va="center",ha="left",fontsize=7)
b.set_yticks([]); b.set_xlim(0,h*1.3); b.set_xlabel("Loci"); b.set_title("Paired-test hits (delta 0.02)",loc="left",fontsize=8)
for ax in (a,b): ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
fig.text(0.005,0.975,"A",fontsize=10,fontweight="bold"); fig.text(0.675,0.975,"B",fontsize=10,fontweight="bold"); fig.subplots_adjust(left=0.33,right=0.985,top=0.92,bottom=0.12)
fig.savefig(OUT+"figs/figS_ancestry_funnel.png",dpi=300); fig.savefig(OUT+"figs/figS_ancestry_funnel.pdf"); print("done")