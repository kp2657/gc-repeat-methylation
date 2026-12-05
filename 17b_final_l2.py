# 14b: flow chart from the variable set to the ancestry-replicated set. Stages: variable loci -> testable in >=2 ancestry groups -> meta-analysis threshold test (change across length range > 0.02, BH q<0.05) -> replicates (>=2 groups |z|>2, none opposite).
import os,sys,textwrap,shutil,datetime; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT
import numpy as np,pandas as pd,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from scipy import stats
from figlib import *
GRY="#999999"; SKY="#56B4E9"; BLUE="#0072B2"; GRN="#009E73"; DELTA=0.02
oc=pd.read_csv(OUT+"fig1/outlier_calls_v4.csv"); d=pd.read_csv(OUT+"fig1/allele_anc_all_l2.csv"); d=d[np.isfinite(d.z)&(d.se>0)].copy(); d["rng"]=(d.len_p95-d.len_p05).clip(lower=1e-9)
W={k:d.pivot(index="idx",columns="anc",values=k) for k in ("z","beta","se","rng")}; b=W["beta"]; s=W["se"]; w=1/s**2; k=b.notna().sum(axis=1); bm=(w*b).sum(axis=1)/w.sum(axis=1); sm=1/np.sqrt(w.sum(axis=1)); rm=W["rng"].median(axis=1)
M=pd.DataFrame(dict(k=k,beta_m=bm,se_m=sm,z_m=bm/sm,eff_m=bm*rm,se_eff=sm*rm)); M=M[M.k>=2].copy()
def bh(p):
    o=np.argsort(p); r=np.empty(len(p)); r[o]=np.arange(1,len(p)+1); q=np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]; out=np.empty(len(p)); out[o]=np.minimum(q,1); return out
M["p_delta"]=stats.norm.sf((M.eff_m.abs()-DELTA)/M.se_eff); M["q_delta"]=bh(M.p_delta.values); M["q0"]=bh(2*stats.norm.sf(M.z_m.abs().values))
zz=W["z"].reindex(M.index); pos=(zz>2).sum(axis=1); neg=(zz<-2).sum(axis=1); M["n_pos"]=pos; M["n_neg"]=neg; M["agree"]=((pos==0)|(neg==0))&((pos+neg)>=2)
S0=set(oc.idx); S1=set(M.index); s2=M[(M.q0<0.05)&(M.eff_m.abs()>=DELTA)]; S2=set(s2.index); s3=s2[s2.agree]; S3=set(s3.index)
th=pd.read_csv(OUT+"fig1/graded_threshold_test.csv"); hits=set(th.idx[th.q_d002<0.05]); N=[len(S0),len(S1),len(S2),len(S3)]; Hn=[len(S0&hits),len(S1&hits),len(S2&hits),len(S3&hits)]
print("counts",N,"| paired hits",Hn,"| final positive %d negative %d"%((s3.beta_m>0).sum(),(s3.beta_m<0).sum()))
print("variant: threshold test (lower bound above 0.02) & agree: %d | q0<.05 only (no floor): %d | z_m>=5 & floor: %d"%(((M.q_delta<0.05)&M.agree).sum(),(M.q0<0.05).sum(),((M.z_m.abs()>=5)&(M.eff_m.abs()>=DELTA)).sum())); print("sensitivity: |z_m|>=5 & eff>=.02 among agree: %d | Bonferroni z>=%.2f among testable: %d | testable with q_delta<.05 but no agree: %d"%(((M.z_m.abs()>=5)&(M.eff_m.abs()>=DELTA)&M.agree).sum(),stats.norm.isf(0.025/len(M)),(M.z_m.abs()>=stats.norm.isf(0.025/len(M))).sum(),len(S2-S3)))
print("final by k groups:",s3.k.value_counts().sort_index().to_dict(),"| median |eff| %.3f"%s3.eff_m.abs().median())
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]; mot=[x[3].split("MOTIFS=")[1].split(";")[0].split(",")[0] for x in bed]
out=s3.copy(); out["chrom"]=[bed[j][0] for j in out.index]; out["pos"]=[bed[j][1] for j in out.index]; out["motif"]=[mot[j] for j in out.index]; out["direction"]=np.where(out.beta_m>0,"longer=more methylated","longer=less methylated"); out.to_csv(OUT+"fig1/ancestry_replicated_loci_l2.csv",index_label="idx"); M.to_csv(OUT+"fig1/allele_anc_meta_v2_l2.csv",index_label="idx")
boxes=[("%s"%format(N[0],","),"Variable repeats\nrun",GRY,"black"),("%s"%format(N[1],","),"Modeled in at least\n2 ancestry groups",SKY,"black"),("%s"%format(N[2],","),"Significant methylation\nchange of at least 0.02",BLUE,"white"),("%s"%format(N[3],","),"Replicated across\nancestry groups",GRN,"white")]
rules=["within-ancestry model:\n≥ 200 alleles, ≥ 3 lengths,\nmodal allele ≤ 95%","meta-analysis, FDR 5%,\nchange across length\nrange ≥ 0.02","≥ 2 groups with |z| > 2,\nnone significant in the\nopposite direction"]
lost=["","lost %s: modeled in\n≤ 1 group"%format(N[0]-N[1],","),"lost %s: not significant\nor change < 0.02"%format(N[1]-N[2],","),"lost %s: fewer than 2\nsignificant groups or\nopposite sign"%format(N[2]-N[3],",")]
fig=plt.figure(figsize=(9.6,3.5)); ax=fig.add_axes([0.02,0.03,0.96,0.94]); ax.set_xlim(0,100); ax.set_ylim(0,100); ax.axis("off"); bw=15.0; gw=(100-4*bw)/3; ytop=96; bh=26
for i,(n,l,c_,tc) in enumerate(boxes):
    x0=i*(bw+gw); ax.add_patch(FancyBboxPatch((x0,ytop-bh),bw,bh,boxstyle="round,pad=0,rounding_size=1.2",fc=c_,ec="none")); ax.text(x0+bw/2,ytop-bh*0.36,n,ha="center",va="center",fontsize=10,fontweight="bold",color=tc); ax.text(x0+bw/2,ytop-bh*0.74,l,ha="center",va="center",fontsize=7,color=tc,linespacing=1.05)
    if i<3:
        ax.annotate("",xy=(x0+bw+gw-0.4,ytop-bh/2+3),xytext=(x0+bw+0.4,ytop-bh/2+3),arrowprops=dict(arrowstyle="-|>",color="#555555",lw=0.8)); ax.text(x0+bw+gw/2,ytop-bh/2-0.5,rules[i],ha="center",va="top",fontsize=7,color="#333333",linespacing=1.05)
    if lost[i]: ax.text(x0,ytop-bh-4,lost[i],ha="left",va="top",fontsize=7,color="#666666",linespacing=1.05)
    ax.text(x0,ytop-bh-24,"paired-test hits: %d of %d"%(Hn[i],Hn[0]),ha="left",va="top",fontsize=7,color="#666666")
ax.text(3*(bw+gw),ytop-bh-34,"%d longer = more methylated\n%d longer = less methylated"%((s3.beta_m>0).sum(),(s3.beta_m<0).sum()),ha="left",va="top",fontsize=7,color="#666666",linespacing=1.05)
fig.savefig(OUT+"figs/figS_ancestry_flow_l2tmp.png",dpi=300); fig.savefig(OUT+"figs/figS_ancestry_flow_l2tmp.pdf")
ar=OUT+"figs/_archive/"; os.makedirs(ar,exist_ok=True)
for f in ("figS_ancestry_funnel.png","figS_ancestry_funnel.pdf"):
    if os.path.exists(OUT+"figs/"+f): shutil.move(OUT+"figs/"+f,ar+f); open(ar+"MANIFEST.txt","a").write("%s\t%s\tsuperseded by figS_ancestry_flow_l2tmp (bar-graph funnel replaced by flow chart)\n"%(datetime.date.today(),f))
print("done")