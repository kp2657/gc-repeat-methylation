
import os,sys,glob
D=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(D);sys.path.insert(0,D)
from matplotlib import font_manager as fm
for f in glob.glob(D+"fonts/*.otf")+glob.glob(os.path.expanduser("~/.fonts/*.otf")):fm.fontManager.addfont(f)
import importlib,palette;importlib.reload(palette)
import numpy as np,pandas as pd,matplotlib.pyplot as plt
from config import IN,OUT
COL={"afr":"#0072B2","eur":"#009E73","amr":"#CC79A7","eas":"#56B4E9","sas":"#555555"};G=list(COL)
H=os.path.expanduser("~");P=IN+"trgt_parsed/";A=H+"/cohort_v2/arrays/";AR=H+"/cohort_v2/arrays_roi/";HL=H+"/cohort_v2/arrays_hp_len/";GAP=3;MINR=3;MINC=5
pers=[int(l.strip()) for l in open(H+"/trgt_parsed/persons.txt")];spers=[l.strip() for l in open(A+"persons.txt")];si={p:i for i,p in enumerate(spers)};sel=np.array([si[str(p)] for p in pers]);npers=len(pers)
anc=pd.read_csv(OUT+"fig1/person_covariates.csv").anc.values
ld=lambda f:np.load(f,mmap_mode="r")[sel]
l1=ld(HL+"l1.npy");l2=ld(HL+"l2.npy");n1=ld(A+"n1.npy");n2=ld(A+"n2.npy");m1=ld(AR+"fm1.npy");m2=ld(AR+"fm2.npy");c1=ld(AR+"fc1.npy");c2=ld(AR+"fc2.npy")
Lg=np.load(P+"long_len_loci_major.npy",mmap_mode="r");Sh=np.load(P+"short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")];mot=[b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0] for b in bed];mlen=np.array([len(m) for m in mot])
d=pd.read_csv(OUT+"cpg_all/ancestry_paired_ld780_INTERNAL.csv").set_index("idx")
def okloc(j):return j in d.index and np.isfinite(d.loc[j,"beta_meta"])
J=next((j for j in [4893,11021,1457] if okloc(j)),1457);print("locus",J,bed[J][0],bed[J][1],mot[J])
j=J;L=np.asarray(Lg[j],float)/mlen[j];S=np.asarray(Sh[j],float)/mlen[j];a=np.asarray(l1[:,j],float);b=np.asarray(l2[:,j],float);r1=np.asarray(n1[:,j]);r2=np.asarray(n2[:,j]);cA=np.asarray(c1[:,j],float);cB=np.asarray(c2[:,j],float);mA=np.asarray(m1[:,j],float);mB=np.asarray(m2[:,j],float)
okb=(r1>=MINR)&(r2>=MINR)&~np.isnan(a)&~np.isnan(b)&~np.isnan(L)&~np.isnan(S)&(cA>=MINC)&(cB>=MINC);gap=L-S;hom=okb&(gap<=0);conf=okb&(gap>GAP);longA=a>=b;pid=np.arange(npers)
mlong=np.where(longA,mA,mB);clong=np.where(longA,cA,cB);mshort=np.where(longA,mB,mA);cshort=np.where(longA,cB,cA)
ln=np.concatenate([L[hom],L[hom],L[conf],S[conf]]);mc=np.concatenate([mA[hom],mB[hom],mlong[conf],mshort[conf]]);cc=np.concatenate([cA[hom],cB[hom],clong[conf],cshort[conf]]);pp=np.concatenate([pid[hom],pid[hom],pid[conf],pid[conf]]);fr=mc/np.maximum(cc,1);ac=anc[pp];keep=np.isin(ac,G)&(cc>0)
fig=plt.figure(figsize=(globals().get("RW",7.6),3.0));sd=fig.add_gridspec(2,3,hspace=0.5,wspace=0.14);rng=np.random.default_rng(1);axs=[]
xmax=float(np.nanpercentile(ln[keep],99.5))*1.05;ym=(max(0.0,float(np.nanmin(fr[keep]))-.05),min(1.0,float(np.nanmax(fr[keep]))+.05))
for i,g in enumerate(G):
    a_=fig.add_subplot(sd[i//3,i%3],sharey=axs[0] if axs else None,sharex=axs[0] if axs else None);axs.append(a_)
    m=keep&(ac==g)&np.isfinite(ln)&np.isfinite(fr);x=ln[m];y=fr[m]
    s_=rng.choice(len(x),min(2500,len(x)),replace=False);a_.scatter(x[s_],y[s_],s=2,color=COL[g],alpha=.08,lw=0,rasterized=True);xr=np.round(x).astype(int)
    for v in np.unique(xr):
        k=xr==v
        if k.sum()>20:mu=y[k].mean();se=y[k].std(ddof=1)/np.sqrt(k.sum());a_.errorbar(v,mu,yerr=1.96*se,fmt="o",ms=2.5,color=COL[g],ecolor=COL[g],elinewidth=.6,capsize=0,zorder=3)
    a_.set_xlim(0,xmax);a_.set_ylim(*ym);a_.set_title("%s (n = %s)"%(g.upper(),format(len(x),",")),loc="left",fontsize=8)
    for s in("top","right"):a_.spines[s].set_visible(False)
    if i in(0,3):a_.set_ylabel("Flank methylation")
    else:a_.tick_params(labelleft=False)
    if i>=2:a_.set_xlabel("Repeat length (units)")
    else:a_.tick_params(labelbottom=False)
lg=fig.add_subplot(sd[1,2]);lg.axis("off")
lg.text(0,0.9,"%s:%s"%(bed[J][0],format(int(bed[J][1]),","))+chr(10)+"%s repeat"%mot[J],fontsize=8,fontweight="bold",va="top",transform=lg.transAxes)
fig.savefig(OUT+"figs/fig2v4_D.png",dpi=300,bbox_inches="tight");print("D saved",J)
