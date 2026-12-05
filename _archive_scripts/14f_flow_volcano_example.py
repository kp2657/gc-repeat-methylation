# 14f: three panels (A flow, B volcano, C example by ancestry, no fitted curve); relaxed >=2 lengths: figure with A = vertical flow chart (variable repeats -> ancestry-replicated set) and B = example locus chr8:688271 (CCCCG), flank methylation vs repeat length by ancestry group.
import os,sys,shutil,datetime; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT
import numpy as np,pandas as pd,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.gridspec import GridSpec
from figlib import *
BLUE="#0072B2"; SKY="#56B4E9"; GRN="#009E73"; PUR="#CC79A7"; DELTA=float(os.environ.get("FLOOR","0.02")); J=4893
COL={"afr":"#0072B2","eur":"#009E73","amr":"#CC79A7","eas":"#56B4E9","sas":"#555555"}; G=list(COL)
oc=pd.read_csv(OUT+"fig1/outlier_calls_v4.csv"); M=pd.read_csv(OUT+"fig1/allele_anc_meta_v2_l2.csv",index_col="idx"); s2=M[(M.q0<0.05)&(M.eff_m.abs()>=DELTA)]; s3=s2[s2.agree]; N=[oc.idx.nunique(),len(M),len(s2),len(s3)]; print("counts",N)
H=os.path.expanduser("~"); P=IN+"trgt_parsed/"; A=H+"/cohort_v2/arrays/"; AR=H+"/cohort_v2/arrays_roi/"; HL=H+"/cohort_v2/arrays_hp_len/"; GAP=3; MINR=3; MINC=5
pers=[int(l.strip()) for l in open(H+"/trgt_parsed/persons.txt")]; spers=[l.strip() for l in open(A+"persons.txt")]; si={p:i for i,p in enumerate(spers)}; sel=np.array([si[str(p)] for p in pers]); npers=len(pers); anc=pd.read_csv(OUT+"fig1/person_covariates.csv").anc.values
ld=lambda f: np.load(f,mmap_mode="r")[sel]
l1=ld(HL+"l1.npy"); l2=ld(HL+"l2.npy"); n1=ld(A+"n1.npy"); n2=ld(A+"n2.npy"); m1=ld(AR+"fm1.npy"); m2=ld(AR+"fm2.npy"); c1=ld(AR+"fc1.npy"); c2=ld(AR+"fc2.npy")
Lg=np.load(P+"long_len_loci_major.npy",mmap_mode="r"); Sh=np.load(P+"short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]; mot=[b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0] for b in bed]; mlen=np.array([len(m) for m in mot])
j=J; L=np.asarray(Lg[j],float)/mlen[j]; S=np.asarray(Sh[j],float)/mlen[j]; a=np.asarray(l1[:,j],float); b=np.asarray(l2[:,j],float); r1=np.asarray(n1[:,j]); r2=np.asarray(n2[:,j]); cA=np.asarray(c1[:,j],float); cB=np.asarray(c2[:,j],float); mA=np.asarray(m1[:,j],float); mB=np.asarray(m2[:,j],float)
okb=(r1>=MINR)&(r2>=MINR)&~np.isnan(a)&~np.isnan(b)&~np.isnan(L)&~np.isnan(S)&(cA>=MINC)&(cB>=MINC); gap=L-S; hom=okb&(gap<=0); conf=okb&(gap>GAP); longA=a>=b; pid=np.arange(npers)
mlong=np.where(longA,mA,mB); clong=np.where(longA,cA,cB); mshort=np.where(longA,mB,mA); cshort=np.where(longA,cB,cA)
ln=np.concatenate([L[hom],L[hom],L[conf],S[conf]]); mc=np.concatenate([mA[hom],mB[hom],mlong[conf],mshort[conf]]); cc=np.concatenate([cA[hom],cB[hom],clong[conf],cshort[conf]]); pp=np.concatenate([pid[hom],pid[hom],pid[conf],pid[conf]]); fr=mc/np.maximum(cc,1); ac=anc[pp]; keep=np.isin(ac,G)&(cc>0)
r=M.loc[j]; print("locus",bed[j][0],bed[j][1],mot[j],"eff_m %.3f z_m %.1f k %d"%(r.eff_m,r.z_m,r.k))
from scipy import stats
nfdr=int((M.q0<0.05).sum()); N5=[N[0],N[1],nfdr,N[2],N[3]]; print("steps",N5,"floor",DELTA)
steps=[("Variable repeats",N5[0]),("Testable in ≥ 2 groups",N5[1]),("Significant (FDR 5%)",N5[2]),("Change ≥ %g"%DELTA,N5[3]),("Replicated across groups",N5[4])]
rules=["In ≥ 2 ancestry groups, each with@≥ 200 alleles, ≥ 2 lengths,@main allele ≤ 95%","Meta-analysis across groups,@FDR 5% against no change","Methylation change across the@repeat-length range ≥ %g"%DELTA,"Same direction: ≥ 2 groups@with |z| > 2, none opposite"]
fig=plt.figure(figsize=(7.6,7.4)); gs=GridSpec(1,2,figure=fig,width_ratios=[1.3,2.2],wspace=0.14,left=0.01,right=0.99,top=0.96,bottom=0.07)
ax=fig.add_subplot(gs[0]); ax.set_xlim(0,100); ax.set_ylim(0,100); ax.axis("off")
n=len(steps); bh=8.0; bw=62.0; gap=(100-n*bh)/(n-1)
for i,(lab,cnt) in enumerate(steps):
    y0=100-(i+1)*bh-i*gap; last=(i==n-1)
    ax.add_patch(FancyBboxPatch((0,y0),bw,bh,boxstyle="round,pad=0,rounding_size=1.5",fc="#D9D9D9" if last else "#F2F2F2",ec="#333333" if last else "#8C8C8C",lw=0.7))
    ax.text(bw/2,y0+bh*0.66,format(cnt,","),ha="center",va="center",fontsize=8,fontweight="bold")
    ax.text(bw/2,y0+bh*0.27,lab,ha="center",va="center",fontsize=7)
    if i<n-1:
        ax.annotate("",xy=(bw/2,y0-gap+0.4),xytext=(bw/2,y0-0.4),arrowprops=dict(arrowstyle="-|>",color="#555555",lw=0.8,shrinkA=0,shrinkB=0))
        ax.text(bw/2+3,y0-gap/2,rules[i].replace("@",chr(10)),ha="left",va="center",fontsize=7,color="#444444",linespacing=1.25)
right=gs[1].subgridspec(2,1,height_ratios=[1,1.3],hspace=0.30)
# B volcano
bv=fig.add_subplot(right[0]); Z=M.z_m.abs().clip(lower=0.3)
fin=M.index.isin(s3.index); pos=M.eff_m>0
bv.scatter(M.eff_m[~fin],Z[~fin],s=3,color="#BBBBBB",alpha=0.5,lw=0,rasterized=True)
bv.scatter(M.eff_m[fin&pos],Z[fin&pos],s=5,color="#0072B2",lw=0,rasterized=True,label="Longer = more methylated (%d)"%int((fin&pos).sum()))
bv.scatter(M.eff_m[fin&~pos],Z[fin&~pos],s=5,color="#CC79A7",lw=0,rasterized=True,label="Longer = less methylated (%d)"%int((fin&~pos).sum()))
zf=M.z_m.abs()[M.q0<0.05].min(); bv.axhline(zf,color="#555555",lw=0.6,ls="--"); [bv.axvline(s_*DELTA,color="#555555",lw=0.6,ls="--") for s_ in (-1,1)]
bv.scatter([M.eff_m.loc[J]],[Z.loc[J]],s=40,facecolors="none",edgecolors="black",lw=0.8,label="chr8:688,271 (panel C)")
bv.set_yscale("log"); bv.set_xlabel("Methylation change across the repeat-length range"); bv.set_ylabel("Meta-analysis |z|")
bv.legend(frameon=False,fontsize=7,loc="upper left",bbox_to_anchor=(1.0,1.0),borderaxespad=0.2,handletextpad=0.3) if False else bv.legend(frameon=False,fontsize=7,loc="lower right",borderaxespad=0.2,handletextpad=0.3)
for s_ in ("top","right"): bv.spines[s_].set_visible(False)
sub=right[1].subgridspec(2,3,hspace=0.50,wspace=0.14)
rng=np.random.default_rng(1); axs=[]
for i,g in enumerate(G):
    a_=fig.add_subplot(sub[i//3,i%3],sharey=axs[0] if axs else None); axs.append(a_)
    m=keep&(ac==g)&np.isfinite(ln)&np.isfinite(fr); x=ln[m]; y=fr[m]
    sel_=rng.choice(len(x),min(2500,len(x)),replace=False); a_.scatter(x[sel_],y[sel_],s=2,color=COL[g],alpha=0.08,lw=0,rasterized=True)
    xr=np.round(x).astype(int)
    for v in np.unique(xr):
        k=xr==v
        if k.sum()>=20:
            mu=y[k].mean(); se=y[k].std(ddof=1)/np.sqrt(k.sum()); a_.errorbar(v,mu,yerr=1.96*se,fmt="o",ms=2.5,color=COL[g],ecolor=COL[g],elinewidth=0.6,capsize=0,zorder=3)
    a_.set_xlim(0,105); a_.set_ylim(0.2,0.95); a_.set_title("%s (n = %s)"%(g.upper(),format(len(x),",")),loc="left",fontsize=8)
    for s_ in ("top","right"): a_.spines[s_].set_visible(False)
    if i in (0,3): a_.set_ylabel("Flank methylation")
    else: a_.tick_params(labelleft=False)
    if i>=2: a_.set_xlabel("Repeat length (units)")
    else: a_.tick_params(labelbottom=False)
lg=fig.add_subplot(sub[1,2]); lg.axis("off")
lg.text(0,0.95,"chr8:688,271"+chr(10)+"CCCCG repeat",fontsize=8,fontweight="bold",va="top",transform=lg.transAxes)
lg.text(0,0.62,"Faint points: haplotypes"+chr(10)+"Dots: mean ± 95% CI"+chr(10)+"  per repeat length (≥ 20)",fontsize=7,va="top",transform=lg.transAxes,linespacing=1.4)
p0=axs[0].get_position(); pb=bv.get_position()
fig.text(0.005,0.985,"A",fontsize=10,fontweight="bold"); fig.text(pb.x0-0.06,0.985,"B",fontsize=10,fontweight="bold"); fig.text(p0.x0-0.06,p0.y1+0.035,"C",fontsize=10,fontweight="bold")
for e,kw in (("png",dict(dpi=300)),("pdf",{})): fig.savefig(OUT+"figs/figS_ancestry_flow_volcano_example."+e,**kw)
print("done")
