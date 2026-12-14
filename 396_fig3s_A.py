"""396: Fig 3 panel A in the Fig 2A style. Writes outputs/figs/fig3s_A.png"""
import sys,os,glob;sys.path.insert(0,os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"));import fontguard
import numpy as np,pandas as pd
import matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
P=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");CA=P+"outputs/cpg_all/";F=P+"outputs/figs/"
chrom=[l.split("\t")[0] for l in open(P+"inputs/trgt_v2/adv12034.trgt.bed")]
D=pd.read_csv(CA+"fig3_susie_rule57_merged_INTERNAL.csv");fin=D[D.final];R=pd.read_csv(CA+"proto_lingo_INTERNAL.csv")
H=pd.concat([pd.read_csv(f) for f in glob.glob(CA+"hap5_s*_INTERNAL.csv")]);H["chrom"]=[chrom[int(i)] for i in H.idx];H=H[H.chrom.str.match(r"chr\d+$")]
C=pd.read_csv(CA+"hap5_called_t4_INTERNAL.csv");C["chrom"]=[chrom[int(i)] for i in C.idx];Ca=C[C.chrom.str.match(r"chr\d+$")]
N_LOC=len(H);N_WIN=int(((H.gain_s>0)|(H.loss_s>0)).sum());N_CL=Ca.idx.nunique();N_RULE=int(R[R.idx.isin(Ca.idx)].call.sum());N_FIN=int(fin.idx.isin(Ca.idx).sum())
FUN=[(N_LOC,"autosomal outlier\nloci scanned",""),(N_CL,"loci with a\nmethylation difference","longest haplotypes vs the rest:\nCpG window, permutation test,\nFDR 4.2%% (%s loci had no window)"%format(N_LOC-N_WIN,",")),(N_RULE,"effect beyond the\ncommon alleles","group methylation outside the\nrange of the common alleles,\nplus a margin"),(N_FIN,"independent","SuSiE: repeat length, not a\nnearby SNP (PIP > 0.95)")]
bw,bh,gap=26,8.6,8.5;top=97;n=len(FUN)
fig,ax=plt.subplots(figsize=(2.9,3.6));ax.set_xlim(-1,92);ax.set_ylim(40,100);ax.axis("off")
for i,(cnt,lab,rule) in enumerate(FUN):
    y0=top-(i+1)*bh-i*gap;last=i==n-1
    ax.add_patch(FancyBboxPatch((0,y0),bw,bh,boxstyle="round,pad=0,rounding_size=1.5",fc="#F5DDB5" if last else "#F2F2F2",ec="#A65E00" if last else "#8C8C8C",lw=0.7))
    ax.text(bw/2,y0+bh*0.74,format(cnt,","),ha="center",va="center",fontsize=8,fontweight="bold")
    ax.text(bw/2,y0+bh*0.30,lab,ha="center",va="center",fontsize=7,linespacing=1.05)
    if i<n-1:
        ax.annotate("",xy=(bw/2,y0-gap+0.4),xytext=(bw/2,y0-0.4),arrowprops=dict(arrowstyle="-|>",color="#555555",lw=0.8,shrinkA=0,shrinkB=0))
        ax.text(bw/2+3,y0-gap/2,FUN[i+1][2],ha="left",va="center",fontsize=7,color="#444444",linespacing=1.2)
fig.savefig(F+"fig3s_A.png",dpi=300,bbox_inches="tight");print("A saved",N_LOC,N_WIN,N_CL,N_RULE,N_FIN)
