# SUPERSEDED rule (SuSiE + FINEMAP). Final rule = SuSiE + lead-SNP conditioning, see fig23/cond_rule.py. Not part of run_fig23_varonly_p50.sh.
"""Stage 35: compose Fig 3 from the called-allele chain. A funnel (gain/loss), B/C AFF3 and LINGO3 example alleles, D overlap with the Fig 2 Confirmed set.
Also prints pooled BH (gain+loss, one table) next to the per-direction counts. Env: F3_OUT (stage 32 outputs), F23_OUT, F3_FIG."""
import os, glob, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
O=os.environ["F3_OUT"]; F=os.environ["F23_OUT"]; FIG=os.environ.get("F3_FIG",O+"/figs"); os.makedirs(FIG,exist_ok=True)
OI=dict(gain="#009E73",loss="#CC79A7",blue="#0072B2",grey="#8C8C8C")
plt.rcParams.update({"font.size":7,"axes.labelsize":8,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})
def bh(p):
    p=np.asarray(p,float); n=len(p); o=np.argsort(p); q=np.empty(n); r=p[o]*n/np.arange(1,n+1); q[o]=np.minimum.accumulate(r[::-1])[::-1]; return np.minimum(q,1)
steps={d:pd.read_csv(F+"/fig_called%s_final/funnel_steps.csv"%d).set_index("step").n for d in ("gain","loss")}
fin={d:pd.read_csv(F+"/fig_called%s_final/final_loci.csv"%d) for d in ("gain","loss")}
sc=pd.concat([pd.concat([pd.read_csv(f) for f in glob.glob(F+"/scan_called%s/*.csv"%d) if os.path.getsize(f)>2]).assign(dir=d) for d in ("gain","loss")])
sc=sc[sc.status=="ok"].copy(); sc["q_pooled"]=bh(sc.p.values)
print("pooled BH q<0.05:",{d:int(((sc.q_pooled<0.05)&(sc["dir"]==d)).sum()) for d in ("gain","loss")},"of",sc["dir"].value_counts().to_dict())
f2=pd.read_csv(F+"/fig_sum_final/final_loci.csv"); c2=set(f2.loc[f2.confirmed.astype(bool),"bed_idx"].astype(int))
conf={d:set(fin[d].loc[fin[d].confirmed.astype(bool),"bed_idx"].astype(int)) for d in fin}
ov={d:(len(conf[d]&c2),len(conf[d]-c2)) for d in conf}; print("overlap with Fig2 Confirmed (in, not in):",ov)
def m(n): return "<=20" if n<=20 else str(int(n))
fig=plt.figure(figsize=(7.2,6.2)); gs=fig.add_gridspec(2,2,height_ratios=[1,1],hspace=.45,wspace=.35)
ax=fig.add_subplot(gs[0,0]); lab=["called (testable)","discovery BH q<0.05","replicated","Detected (SuSiE PIP>0.95)","Confirmed (+FINEMAP PIP>0.5)"]
keys=["assessable (window + >=1 testable ancestry)","discovery BH q<0.05","replicated","Detected (SuSiE PIP>0.95)","Confirmed (+FINEMAP PIP>0.5)"]
y=np.arange(len(keys))[::-1]
for k,(d,off) in enumerate((("gain",.2),("loss",-.2))):
    v=[steps[d].get(x,np.nan) for x in keys]; ax.barh(y+off,v,height=.38,color=OI[d],label=d)
    for yy,vv in zip(y+off,v): ax.text(vv+2,yy,m(vv),va="center",fontsize=7)
ax.set_yticks(y); ax.set_yticklabels(lab); ax.set_xlabel("loci"); ax.legend(frameon=False,fontsize=7); ax.set_title("A  Funnel (called alleles)",loc="left",fontsize=8,fontweight="bold")
MOT=pd.read_csv(os.environ["F3_UNIV"]+"/locus_table_ml2.tsv",sep="\t").set_index("new_index").ReferenceMotif.str.len()
cand=pd.read_csv(O+"/cand_alleles_INTERNAL.csv"); cloud=pd.read_csv(O+"/common_cloud_INTERNAL.csv")
for slot,(b,nm) in zip((gs[0,1],gs[1,0]),((12226,"AFF3"),(85918,"LINGO3"))):
    a=fig.add_subplot(slot); c=cloud[(cloud.bed_idx==b)&(cloud.len_bp>0)]; k=cand[(cand.bed_idx==b)&(cand.len_bp>0)]
    p5,p95,w=k.p5.iloc[0],k.p95.iloc[0],k.w.iloc[0]
    a.axhspan(p5,p95,color="#DDDDDD",alpha=.6,lw=0); a.scatter((c.len_bp/MOT[b]),c.m,s=2,c=OI["grey"],alpha=.25,lw=0,rasterized=True)
    n=k[k.gain]; a.scatter((k[~k.gain].len_bp/MOT[b]),k[~k.gain].m,s=3,c="#B3B3B3",alpha=.5,lw=0); a.scatter((n.len_bp/MOT[b]),n.m,s=8,c=OI["gain"],lw=0)
    a.axhline(p95+w,ls="--",c="k",lw=.6); a.set_xscale("log"); a.set_ylim(-.02,1.02); a.set_xlabel("allele length (repeat units, log)"); a.set_ylabel("window methylation")
    a.set_title("%s  %s: %s called gain alleles"%("B" if nm=="AFF3" else "C",nm,m(len(n))),loc="left",fontsize=8,fontweight="bold")
ax=fig.add_subplot(gs[1,1]); x=np.arange(2)
for i,d in enumerate(("gain","loss")):
    ax.bar(i-.2,ov[d][0],.38,color=OI["blue"],label="also Confirmed in Fig 2" if i==0 else None); ax.bar(i+.2,ov[d][1],.38,color="#B3B3B3",label="not in Fig 2 Confirmed" if i==0 else None)
    ax.text(i-.2,ov[d][0]+1,m(ov[d][0]),ha="center",fontsize=7); ax.text(i+.2,ov[d][1]+1,m(ov[d][1]),ha="center",fontsize=7)
ax.set_xticks(x); ax.set_xticklabels(["gain","loss"]); ax.set_ylabel("Confirmed Fig 3 loci"); ax.legend(frameon=False,fontsize=7); ax.set_title("D  Overlap with Fig 2",loc="left",fontsize=8,fontweight="bold")
fig.savefig(FIG+"/fig3_composed_INTERNAL.png",dpi=300,bbox_inches="tight"); fig.savefig(FIG+"/fig3_composed_INTERNAL.pdf",bbox_inches="tight"); print("saved")
