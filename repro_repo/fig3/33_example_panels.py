"""Stage 33: example allele panels (common cloud, band, threshold, called alleles). Internal inputs; output is aggregate-safe only if counts >20 (checked)."""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
O=os.environ["F3_OUT"]; FIG=os.environ.get("F3_FIG", O+"/figs"); os.makedirs(FIG, exist_ok=True)
EX=[(int(a.split(":")[0]), a.split(":")[1]) for a in os.environ.get("F3_EX","12226:AFF3,85918:LINGO3").split(",")]
plt.rcParams.update({"font.size":7,"axes.labelsize":8,"pdf.fonttype":42,"font.family":"DejaVu Sans"})
MOT=pd.read_csv(os.environ["F3_UNIV"]+"/locus_table_ml2.tsv",sep="\t").set_index("new_index").ReferenceMotif.str.len()
cand=pd.read_csv(O+"/cand_alleles_INTERNAL.csv"); cloud=pd.read_csv(O+"/common_cloud_INTERNAL.csv")
fig,axs=plt.subplots(1,len(EX),figsize=(3.4*len(EX),3.0),squeeze=False)
small=False
for ax,(b,nm) in zip(axs[0],EX):
    c=cloud[(cloud.bed_idx==b)&(cloud.len_bp>0)]; k=cand[(cand.bed_idx==b)&(cand.len_bp>0)]
    p5,p95,w=k.p5.iloc[0],k.p95.iloc[0],k.w.iloc[0]
    ax.axhspan(p5,p95,color="#DDDDDD",alpha=.6,lw=0)
    ax.scatter((c.len_bp/MOT[b]),c.m,s=2,c="#8C8C8C",alpha=.25,lw=0,rasterized=True)
    n=k[k.gain]; o=k[~k.gain]
    ax.scatter((o.len_bp/MOT[b]),o.m,s=3,c="#B3B3B3",alpha=.5,lw=0)
    ax.scatter((n.len_bp/MOT[b]),n.m,s=8,c="#009E73",lw=0)
    ax.axhline(p95+w,ls="--",c="k",lw=.6)
    ax.set_xscale("log"); ax.set_ylim(-.02,1.02)
    ax.set_xlabel("allele length (repeat units, log)"); ax.set_ylabel("window methylation")
    small|=len(n)<=20
    ax.set_title("%s: %s gain alleles"%(nm,"<=20" if len(n)<=20 else len(n)),fontsize=8)
fig.tight_layout(); sfx="_INTERNAL" if small else ""  # counts <=20 are masked in titles; points are person-level so figure stays internal
sfx="_INTERNAL"
fig.savefig(FIG+"/fig3_examples%s.png"%sfx,dpi=300); fig.savefig(FIG+"/fig3_examples%s.pdf"%sfx)
print("done")
