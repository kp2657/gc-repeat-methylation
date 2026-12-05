# 15: example loci from the ancestry-replicated set (401): flank methylation per haplotype vs repeat length, colored by ancestry group, with per-length means (>=20 alleles per point).
# Picks: top 2 positive and top 2 negative by |z_meta| plus 4 random loci from the rest (seed 11), so the panel is not only the extremes.
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT
import numpy as np,pandas as pd,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from figlib import *
H=os.path.expanduser("~"); P=IN+"trgt_parsed/"; A=H+"/cohort_v2/arrays/"; AR=H+"/cohort_v2/arrays_roi/"; HL=H+"/cohort_v2/arrays_hp_len/"; GAP=3; MINR=3; MINC=5
COL={"afr":"#0072B2","eur":"#009E73","amr":"#CC79A7","eas":"#56B4E9","sas":"#555555"}; G=list(COL)
pers=[int(l.strip()) for l in open(H+"/trgt_parsed/persons.txt")]; spers=[l.strip() for l in open(A+"persons.txt")]; si={p:i for i,p in enumerate(spers)}; sel=np.array([si[str(p)] for p in pers]); npers=len(pers)
cov=pd.read_csv(OUT+"fig1/person_covariates.csv"); anc=cov.anc.values
ld=lambda f: np.load(f,mmap_mode="r")[sel]
l1=ld(HL+"l1.npy"); l2=ld(HL+"l2.npy"); n1=ld(A+"n1.npy"); n2=ld(A+"n2.npy"); m1=ld(AR+"fm1.npy"); m2=ld(AR+"fm2.npy"); c1=ld(AR+"fc1.npy"); c2=ld(AR+"fc2.npy")
Lg=np.load(P+"long_len_loci_major.npy",mmap_mode="r"); Sh=np.load(P+"short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]; mot=[b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0] for b in bed]; mlen=np.array([len(m) for m in mot])
def alleles(j):
    L=np.asarray(Lg[j],float)/mlen[j]; S=np.asarray(Sh[j],float)/mlen[j]; a=np.asarray(l1[:,j],float); b=np.asarray(l2[:,j],float); r1=np.asarray(n1[:,j]); r2=np.asarray(n2[:,j])
    cA=np.asarray(c1[:,j],float); cB=np.asarray(c2[:,j],float); mA=np.asarray(m1[:,j],float); mB=np.asarray(m2[:,j],float)
    okb=(r1>=MINR)&(r2>=MINR)&~np.isnan(a)&~np.isnan(b)&~np.isnan(L)&~np.isnan(S)&(cA>=MINC)&(cB>=MINC)
    gap=L-S; hom=okb&(gap<=0); conf=okb&(gap>GAP); longA=a>=b; pid=np.arange(npers)
    mlong=np.where(longA,mA,mB); clong=np.where(longA,cA,cB); mshort=np.where(longA,mB,mA); cshort=np.where(longA,cB,cA)
    ln=np.concatenate([L[hom],L[hom],L[conf],S[conf]]); mc=np.concatenate([mA[hom],mB[hom],mlong[conf],mshort[conf]]); cc=np.concatenate([cA[hom],cB[hom],clong[conf],cshort[conf]]); pp=np.concatenate([pid[hom],pid[hom],pid[conf],pid[conf]])
    return ln,mc/np.maximum(cc,1),cc,pp
R=pd.read_csv(OUT+"fig1/ancestry_replicated_loci.csv",index_col="idx"); R=R[R.k>=4]
top=list(R[R.beta_m>0].z_m.abs().sort_values(ascending=False).index[:2])+list(R[R.beta_m<0].z_m.abs().sort_values(ascending=False).index[:2]); rest=[j for j in R.index if j not in top]; rng=np.random.default_rng(11); pick=top+list(rng.choice(rest,4,replace=False))
fig,axs=plt.subplots(2,4,figsize=(9.6,5.6)); plt.subplots_adjust(hspace=0.62,wspace=0.32,left=0.06,right=0.99,top=0.93,bottom=0.15)
for ax,j in zip(axs.ravel(),pick):
    ln,fr,cc,pp=alleles(int(j)); ac=anc[pp]; r=R.loc[j]; keep=np.isin(ac,G)&(cc>0)
    for g in G:
        m=keep&(ac==g); ax.scatter(ln[m],fr[m],s=2,c=COL[g],lw=0,alpha=0.07,rasterized=True)
    for g in G:
        m=keep&(ac==g); v=np.round(ln[m]); u=np.unique(v); xs=[];ys=[]
        for x in u:
            s=v==x
            if s.sum()>=20: xs.append(x); ys.append(np.average(fr[m][s],weights=cc[m][s]))
        if len(xs)>=2: ax.plot(xs,ys,"-o",color=COL[g],ms=2.5,lw=1)
        elif len(xs)==1: ax.plot(xs,ys,"o",color=COL[g],ms=2.5)
    lo,hi=np.quantile(fr[keep],[0.01,0.99]); ax.set_ylim(max(lo-0.03,0),min(hi+0.03,1)); ax.set_title("%s:%s %s\n%s; effect %+.3f, %d groups"%(r.chrom,int(r.pos),r.motif[:8],"top" if j in top else "random",r.eff_m,int(r.k)),loc="left",fontsize=7)
    ax.set_xlabel("Repeat length (units)"); ax.set_ylabel("Flank methylation")
fig.legend(handles=[Line2D([0],[0],color=COL[g],lw=1.5,marker="o",ms=3,label=g.upper()) for g in G],loc="lower center",ncol=5,frameon=False,fontsize=7)
for L,x,y in (("A",0.005,0.975),): fig.text(x,y,L,fontsize=10,fontweight="bold")
fig.savefig(OUT+"figs/figS_ancestry_example_loci.png",dpi=300); fig.savefig(OUT+"figs/figS_ancestry_example_loci.pdf"); print("picked",[int(x) for x in pick]); print(R.loc[pick,["chrom","pos","motif","k","eff_m","z_m","n_pos","n_neg"]].to_string()); print("done")