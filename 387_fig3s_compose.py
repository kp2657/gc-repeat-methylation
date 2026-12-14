import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));import fontguard
import os,glob,numpy as np,pandas as pd
import matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,Circle
from PIL import Image,ImageChops
P=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");CA=P+"outputs/cpg_all/";FG=P+"outputs/figs/"
plt.rcParams.update({"font.size":7,"axes.titlesize":7,"axes.labelsize":8,"xtick.labelsize":7,"ytick.labelsize":7,"legend.fontsize":7,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})
GN="#009E73";LS="#CC79A7";OR="#E69F00";GY="#B3B3B3"
chrom=[l.split("\t")[0] for l in open(P+"inputs/trgt_v2/adv12034.trgt.bed")];pos=[l.split("\t")[1] for l in open(P+"inputs/trgt_v2/adv12034.trgt.bed")]
D=pd.read_csv(CA+"fig3_susie_rule57_merged_INTERNAL.csv");fin=D[D.final].copy();R=pd.read_csv(CA+"proto_lingo_INTERNAL.csv")
H=pd.concat([pd.read_csv(f) for f in glob.glob(CA+"hap5_s*_INTERNAL.csv")]);H["chrom"]=[chrom[int(i)] for i in H.idx];H=H[H.chrom.str.match(r"chr\d+$")].copy();H["x"]=H[["gain_s","loss_s"]].max(axis=1)
C=pd.read_csv(CA+"hap5_called_t4_INTERNAL.csv");C["chrom"]=[chrom[int(i)] for i in C.idx];Ca=C[C.chrom.str.match(r"chr\d+$")]
Ra=R[R.idx.isin(Ca.idx)];rule_auto=Ra[Ra.call];fin_auto=fin[fin.idx.isin(Ca.idx)]
N_LOC=len(H);N_WIN=int(((H.gain_s>0)|(H.loss_s>0)).sum());N_CALL=len(Ca);N_CL=Ca.idx.nunique();N_RULE=len(rule_auto);N_FIN=len(fin_auto)
print("autosomal loci",N_LOC,"calls",N_CALL,"loci",N_CL,"rule",N_RULE,"final",N_FIN,"(all-chrom final",len(fin),")")
J=pd.read_csv(CA+"jadhav_route_M_check_INTERNAL.csv");J=J[J.idx.notna()];J["idx"]=J.idx.astype(int);GENE=dict(zip(J.idx,J.gene))
fig=plt.figure(figsize=(7.5,5.6));gs=fig.add_gridspec(2,4,left=0.05,right=0.98,top=0.93,bottom=0.12,wspace=0.45,hspace=0.55,width_ratios=[1.15,1.1,1.1,1.1])
ax=fig.add_subplot(gs[0:2,0]);ax.set_xlim(0,10);ax.set_ylim(0,100);ax.axis("off");ax.text(-0.5,100,"A",fontsize=10,fontweight="bold",va="top")
FUN=[(format(N_LOC,","),"autosomal Fig 1\noutlier loci"),(format(N_WIN,","),"with a candidate\nmethylation window"),(format(N_CALL,","),"scan calls (%d loci),\nFDR 4.2%%"%N_CL),(str(N_RULE),"beyond the range of\nthe common alleles"),(str(N_FIN),"SuSiE repeat PIP > 0.95")]
for i,(n,l) in enumerate(FUN):
    y=90-i*20;col="#A65E00" if i==len(FUN)-1 else "#7F7F7F";ax.add_patch(FancyBboxPatch((1.0,y-7),8,14,boxstyle="round,pad=0.2",fc=col,ec="none"))
    ax.text(5,y+3,n,ha="center",va="center",color="w",fontweight="bold",fontsize=7);ax.text(5,y-3,l,ha="center",va="center",color="w",fontsize=7)
    if i<len(FUN)-1:ax.annotate("",xy=(5,y-20+8),xytext=(5,y-8),arrowprops=dict(arrowstyle="-|>",color="k",lw=.6))
# B examples
def ex(a,j,d,title):
    z=np.load("/home/jupyter/gal2/%d_%s.npz"%(j,d));hm=z["hm"];hl=z["hl"];top=z["top"];ok=np.isfinite(hm)&np.isfinite(hl)&(hl>0);hm=hm[ok];hl=hl[ok];top=top[ok]
    p90=np.percentile(hl[~top],90);cm=(~top)&(hl<=p90);ref=hm[cm];gain=d=="gain";lo,hi=np.percentile(ref,[5,95]);w=hi-lo;thr=hi+w if gain else lo-w
    gv=hm[top];gl=hl[top];st=(gv>thr) if gain else (gv<thr);col=GN if gain else LS
    a.scatter(hl[cm],hm[cm],s=2,c="#999999",alpha=.25,lw=0,rasterized=True);a.scatter(gl[~st],gv[~st],s=7,c=col,alpha=.4,lw=0);a.scatter(gl[st],gv[st],s=11,c=col,alpha=1,lw=.4,edgecolors="k")
    a.axhspan(lo,hi,color="#bbbbbb",alpha=.25,lw=0)
    if 0<thr<1:a.axhline(thr,color="k",lw=.5,ls="--")
    a.set_xscale("log");a.set_ylim(-0.03,1.03);a.set_title(title,pad=2);a.set_xlabel("haplotype length (units)");a.set_ylabel("region methylation")
fl=fin[(fin.dir=="loss")].merge(R[["idx","dir","nb","d"]],on=["idx","dir"]).sort_values("nb",ascending=False)
exs=[(10318,"gain"),(1409,"gain"),(6922,"gain")];lj=int(fl.idx.iloc[0]);exs.append((lj,"loss"))
slots=[gs[0,1],gs[0,2],gs[0,3],gs[1,1]]
for k,((j,d),s) in enumerate(zip(exs,slots)):
    a=fig.add_subplot(s);t=("%s %s"%(GENE.get(j,"locus %d"%j),d)) if j in GENE else ("%s:%s %s"%(chrom[j],format(int(pos[j]),","),d));ex(a,j,d,t)
    if k==0:fig.text(0.215,0.985,"B",fontsize=10,fontweight="bold",va="top")
# C volcano
a=fig.add_subplot(gs[1,2]);a.text(-0.35,1.18,"C",transform=a.transAxes,fontsize=10,fontweight="bold",va="top")
Rm=Ra.merge(Ca[["idx","dir","score"]],on=["idx","dir"],how="left");fin_key=set(zip(fin_auto.idx,fin_auto.dir));Rm["isfin"]=[(i,d) in fin_key for i,d in zip(Rm.idx,Rm.dir)];Rm["y"]=np.log10(1+Rm.score)
for gname,col,sg in (("gain",GN,1),("loss",LS,-1)):
    m=Rm.dir.astype(str).str.lower().str.startswith(gname[0]);s_=Rm[m&~Rm.isfin];f_=Rm[m&Rm.isfin]
    a.scatter(sg*s_.d,s_.y,s=4,c=col,alpha=.35,lw=0);a.scatter(sg*f_.d,f_.y,s=9,c=col,alpha=.95,ec="k",lw=.3,label="%s (%d)"%(gname,len(f_)))
a.axvline(0,color="k",lw=.4);a.set_xlabel("effect (group - common alleles)");a.set_ylabel("log10 (1 + scan score)");a.set_title("%s loci scanned; %s with a window\n%d calls"%(format(N_LOC,","),format(N_WIN,","),N_CALL),pad=2)
a.legend(frameon=False,loc="upper center",bbox_to_anchor=(0.5,-0.2),ncol=2,handletextpad=0.2,columnspacing=0.8)
# D Venn with Fig 2
a=fig.add_subplot(gs[1,3]);a.set_xlim(0,10);a.set_ylim(0,10);a.axis("off");a.text(-0.1,10.2,"D",fontsize=10,fontweight="bold",va="top")
f2=set(pd.read_csv(CA+"fig2_final_set_susie_INTERNAL.csv").idx);f3=set(fin_auto.idx);ov=len(f2&f3);n2=len(f2);n3=len(f3)
from math import acos,sqrt,pi
def lens(d,r1,r2):
    if d>=r1+r2:return 0.0
    if d<=abs(r1-r2):return pi*min(r1,r2)**2
    return r1*r1*acos((d*d+r1*r1-r2*r2)/(2*d*r1))+r2*r2*acos((d*d+r2*r2-r1*r1)/(2*d*r2))-0.5*sqrt((-d+r1+r2)*(d+r1-r2)*(d-r1+r2)*(d+r1+r2))
rA=3.0;rB=rA*np.sqrt(n3/n2);tgt=ov/n2*pi*rA**2;lo,hi=abs(rA-rB),rA+rB
for _ in range(60):
    mid=(lo+hi)/2
    if lens(mid,rA,rB)>tgt:lo=mid
    else:hi=mid
dd=(lo+hi)/2;xA=3.4;xB=xA+dd
a.add_patch(Circle((xA,5),rA,fc="#0072B2",alpha=.35,ec="#0072B2",lw=.6));a.add_patch(Circle((xB,5),rB,fc="#A65E00",alpha=.45,ec="#A65E00",lw=.6))
a.text(xA-0.45*rA,5,str(n2-ov),ha="center",va="center",fontsize=8,fontweight="bold");a.text(xB+0.55*rB,5,str(n3-ov),ha="center",va="center",fontsize=8,fontweight="bold");a.text((xB-rB+xA+rA)/2,5,str(ov),ha="center",va="center",fontsize=7,fontweight="bold")
a.text(xA,5+rA+0.4,"Fig 2: length-dependent\n(n=%d)"%n2,ha="center",va="bottom",fontsize=7,color="#0072B2");a.text(xB,5-rB-0.4,"Fig 3: flank-driven\n(n=%d)"%n3,ha="center",va="top",fontsize=7,color="#A65E00");a.text(5,0.2,"area to scale",ha="center",fontsize=7,color="#555555")
print("venn fig2",n2,"fig3",n3,"overlap",ov)
fig.savefig(FG+"fig3s_top.png",dpi=304)
def trim(im):
    im=im.convert("RGB");b=ImageChops.difference(im,Image.new("RGB",im.size,"white")).getbbox();return im.crop(b) if b else im
T=Image.open(FG+"fig3s_top.png").convert("RGB");Hk=trim(Image.open(FG+"fig3s_HK.png"));W=T.width;Hk=Hk.resize((W,int(Hk.height*W/Hk.width)))
out=Image.new("RGB",(W,T.height+40+Hk.height),"white");out.paste(T,(0,0));out.paste(Hk,(0,T.height+40));out.save(FG+"fig3s_final_draft_52.png");out.save(FG+"fig3s_final_draft_52.pdf");print("composed",out.size)
