# 06: supplement figure for the 24 methylated TREs of Jadhav et al. 2024 (Nat Genet 56:2322; Supp Table 3 source column + Fig 1).
# A: Figure 1A-style funnel (24 -> screened -> variable -> outlier) with the lost loci and reasons. B: allele-length distributions of the two loci lost at the outlier step (MYL12B, NOP56): no expansion tail.
# The 4 literature loci (BCL2L11, FMR1, AFF2, TMEM185A) are excluded. Reads outputs/fig1/jadhav_funnel.csv.
import os,sys,textwrap; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT,THRESH
import pandas as pd,numpy as np
from figlib import *
from matplotlib.patches import FancyBboxPatch
from matplotlib.gridspec import GridSpec
d=pd.read_csv(OUT+"fig1/jadhav_funnel.csv"); lit=["BCL2L11","FMR1","AFF2","TMEM185A"]; d=d[~d.gene.isin(lit)].reset_index(drop=True); assert len(d)==24
s=[list(d.gene), list(d.gene[d.mapped]), list(d.gene[d.variable]), list(d.gene[d.outlier])]
conf=set(d.gene[d.conf]); why={"FAM111B":"mappability 0.78 (< 0.80)","ZNF713":"mappability 0.76 (< 0.80)","MYL12B":"no expansion tail (B)","NOP56":"no expansion tail (B)"}
boxes=[(str(len(s[0])),"Jadhav methylated\nTREs",GRY,"k"),(str(len(s[1])),"Screened repeats",SKY,"k"),(str(len(s[2])),"Variable repeats",BLUE,"w"),(str(len(s[3])),"Outlier repeats",ORG,"k")]
rules=["in catalog,\nmappability ≥ 0.80","SD ≥ 1 unit or\n≥ 0.2% outlier alleles","longest ≥ %d× 90th pct\nor gap ≥ %d× bulk spread"%(THRESH,THRESH)]
fig=plt.figure(figsize=(9.6,7.4)); gs=GridSpec(2,1,figure=fig,height_ratios=[2.45,1.55],hspace=0.30,left=0.04,right=0.98,top=0.975,bottom=0.075)
ax=fig.add_subplot(gs[0]); ax.set_xlim(0,100); ax.set_ylim(0,100); ax.axis("off")
bw=15.0; gw=(100-4*bw)/3; ytop=94; bh=15
for i,(n,l,c_,tc) in enumerate(boxes):
    x0=i*(bw+gw); ax.add_patch(FancyBboxPatch((x0,ytop-bh),bw,bh,boxstyle="round,pad=0,rounding_size=1.2",fc=c_,ec="none"))
    ax.text(x0+bw/2,ytop-bh*0.36,n,ha="center",va="center",fontsize=10,fontweight="bold",color=tc); ax.text(x0+bw/2,ytop-bh*0.74,l,ha="center",va="center",fontsize=7,color=tc,linespacing=1.05)
    if i<3:
        xa=x0+bw+0.4; xb=x0+bw+gw-0.4; ax.annotate("",xy=(xb,ytop-bh/2+2),xytext=(xa,ytop-bh/2+2),arrowprops=dict(arrowstyle="-|>",color="#555555",lw=0.8))
        ax.text(x0+bw+gw/2,ytop-bh/2-0.2,rules[i],ha="center",va="top",fontsize=7,color="#333333",linespacing=1.05)
LH=4.0
for i in range(4):
    x0=i*(bw+gw); names=s[i]; ncol=2; cw=bw/ncol+1.0; y=ytop-bh-5.0
    for j,g in enumerate(names):
        r,c=divmod(j,ncol); ax.text(x0+c*cw,y-r*LH,g,ha="left",va="center",fontsize=7,style="italic",color="black")
    yl=y-((len(names)+ncol-1)//ncol)*LH-2.4
    if i>0:
        lost=[g for g in s[i-1] if g not in s[i]]
        for j,g in enumerate(lost):
            ax.text(x0,yl-j*7.4,"lost: ",ha="left",va="top",fontsize=7,color="#666666"); ax.text(x0+3.6,yl-j*7.4,g,ha="left",va="top",fontsize=7,color="#666666",style="italic"); ax.text(x0,yl-j*7.4-3.5,why.get(g,""),ha="left",va="top",fontsize=7,color="#666666")
fig.text(0.012,0.985,"A",fontsize=10,fontweight="bold",va="top")
# B: allele length distributions of the two loci lost at the outlier step
Lg=np.load(IN+"trgt_parsed/long_len_loci_major.npy",mmap_mode="r"); Sh=np.load(IN+"trgt_parsed/short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]; mlen=np.array([len(b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0]) for b in bed])
import json; H=os.path.expanduser("~"); J=json.load(open(H+"/trgt_s1_parsed/map_out.json"))["jadhav"]; mask=np.load(H+"/trgt_s1_parsed/adv_mask_final.npy"); rank=np.cumsum(mask)-1; idx={r[0]:int(rank[r[6]]) for r in J if r[5]==1 and r[6]>=0 and mask[r[6]]}
gsB=GridSpec(1,2,figure=fig,left=0.10,right=0.96,top=0.33,bottom=0.09,wspace=0.28)
for k,g in enumerate(["MYL12B","NOP56"]):
    j=idx[g]; a=np.concatenate([np.asarray(Lg[j],float),np.asarray(Sh[j],float)]); a=a[np.isfinite(a)&(a>0)]; p90=np.percentile(a,90); med=np.median(a); q1,q3=np.percentile(a,[25,75]); sc=max(q3-q1,mlen[j]); u=np.unique(a[a>med]); gmax=np.diff(np.concatenate([[med],u])).max()
    au=a/mlen[j]; vals,cnt=np.unique(np.round(au).astype(int),return_counts=True); axb=fig.add_subplot(gsB[k])
    axb.bar(vals,cnt,width=0.85,color="#999999"); axb.set_yscale("log"); axb.set_ylim(0.5,cnt.max()*3)
    axb.axvline(p90/mlen[j],color="#333333",lw=0.8,ls="--"); axb.axvline(THRESH*p90/mlen[j],color="#D55E00",lw=0.8,ls=":")
    axb.set_xlim(0,max(THRESH*p90/mlen[j]*1.12,au.max()*1.1)); axb.set_xlabel("length (repeat units)",fontsize=8,labelpad=2); axb.set_ylabel("alleles (log scale)" if k==0 else "",fontsize=8,labelpad=2)
    axb.tick_params(labelsize=7,length=2); axb.spines[["top","right"]].set_visible(False)
    axb.set_title(g,fontsize=8,style="italic",loc="left",pad=13)
    axb.text(0,1.02,"longest allele = %.1f× 90th pct; largest gap = %.1f× bulk spread"%(a.max()/p90,gmax/sc),transform=axb.transAxes,fontsize=7,ha="left",va="bottom")
    axb.text(p90/mlen[j],1.0,"90th pct",transform=axb.get_xaxis_transform(),fontsize=7,ha="center",va="bottom",color="#333333") if False else None
fig.text(0.012,0.395,"B",fontsize=10,fontweight="bold",va="top")
os.makedirs(OUT+"figs",exist_ok=True)
for ext in ("png","pdf"): fig.savefig(OUT+"figs/figS_jadhav24_funnel."+ext,dpi=300)
print({"n":[len(x) for x in s]})