# 14d: figure with A = vertical flow chart (variable repeats -> ancestry-replicated set) and B = example locus chr8:688271 (CCCCG), flank methylation vs repeat length by ancestry group.
import os,sys,shutil,datetime; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT
import numpy as np,pandas as pd,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.gridspec import GridSpec
from figlib import *
BLUE="#0072B2"; SKY="#56B4E9"; GRN="#009E73"; PUR="#CC79A7"; DELTA=0.02; J=4893
COL={"afr":"#0072B2","eur":"#009E73","amr":"#CC79A7","eas":"#56B4E9","sas":"#555555"}; G=list(COL)
oc=pd.read_csv(OUT+"fig1/outlier_calls_v4.csv"); M=pd.read_csv(OUT+"fig1/allele_anc_meta_v2.csv",index_col="idx"); s2=M[(M.q0<0.05)&(M.eff_m.abs()>=DELTA)]; s3=s2[s2.agree]; N=[oc.idx.nunique(),len(M),len(s2),len(s3)]; print("counts",N)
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
fig=plt.figure(figsize=(7.2,3.9)); gs=GridSpec(1,2,figure=fig,width_ratios=[1,1.1],wspace=0.12,left=0.015,right=0.985,top=0.94,bottom=0.17)
ax=fig.add_subplot(gs[0]); ax.set_xlim(0,100); ax.set_ylim(0,100); ax.axis("off")
boxes=[(format(N[0],","),"Variable repeats",BLUE,"white"),(format(N[1],","),"Modeled in ≥ 2 groups",SKY,"black"),(format(N[2],","),"Methylation change ≥ 0.02",GRN,"white"),(format(N[3],","),"Replicated across groups",PUR,"black")]
rules=["within-ancestry model: ≥ 200 alleles,\n≥ 3 lengths, modal allele ≤ 95%,\nfit in ≥ 2 ancestry groups","meta-analysis, FDR 5%, change\nacross the length range ≥ 0.02","≥ 2 groups with |z| > 2 and none\nsignificant in the opposite direction"]
bw=40.0; bh=15.5; gh=(100-4*bh)/3; bx=0.0
for i,(n,l,c_,tc) in enumerate(boxes):
    y1=100-i*(bh+gh); y0=y1-bh; ax.add_patch(FancyBboxPatch((bx,y0),bw,bh,boxstyle="round,pad=0,rounding_size=1.2",fc=c_,ec="none"))
    ax.text(bx+bw/2,y0+bh*0.66,n,ha="center",va="center",fontsize=8,fontweight="bold",color=tc); ax.text(bx+bw/2,y0+bh*0.30,l,ha="center",va="center",fontsize=7,color=tc,linespacing=1.05,wrap=True)
    if i<3:
        ax.annotate("",xy=(bx+bw/2,y0-gh+0.6),xytext=(bx+bw/2,y0-0.6),arrowprops=dict(arrowstyle="-|>",color="#444444",lw=0.8)); ax.text(bx+bw/2+3.5,y0-gh/2,rules[i],ha="left",va="center",fontsize=7,color="#555555",linespacing=1.1)
bx2=fig.add_subplot(gs[1]); 
for g in G:
    m=keep&(ac==g); bx2.scatter(ln[m],fr[m],s=3,c=COL[g],lw=0,alpha=0.08,rasterized=True)
for g in G:
    m=keep&(ac==g); v=np.round(ln[m]); xs=[];ys=[]
    for x in np.unique(v):
        s=v==x
        if s.sum()>=20: xs.append(x); ys.append(np.average(fr[m][s],weights=cc[m][s]))
    bx2.plot(xs,ys,"-o",color=COL[g],ms=3,lw=1.1)
bx2.set_xlabel("Repeat length (units)"); bx2.set_ylabel("Flank methylation"); bx2.set_title("chr8:688,271, CCCCG repeat",loc="left",fontsize=8,x=0.06,pad=6)
bx2.set_ylim(0.2,0.95); bx2.spines["top"].set_visible(False); bx2.spines["right"].set_visible(False)
fig.legend(handles=[Line2D([0],[0],color=COL[g],lw=1.5,marker="o",ms=3,label=g.upper()) for g in G],loc="lower right",bbox_to_anchor=(0.985,0.0),ncol=5,frameon=False,fontsize=7,columnspacing=1.0,handlelength=1.4)
fig.text(0.005,0.975,"A",fontsize=10,fontweight="bold"); fig.text(0.49,0.975,"B",fontsize=10,fontweight="bold")
ar=OUT+"figs/_archive/"; os.makedirs(ar,exist_ok=True)
for f in ("figS_ancestry_flow.png","figS_ancestry_flow.pdf"):
    
    if os.path.exists(OUT+"figs/"+f) and not os.path.exists(ar+f.replace("flow","flow_v2_horizontal")): shutil.copy2(OUT+"figs/"+f,ar+f.replace("flow","flow_v2_horizontal")); open(ar+"MANIFEST.txt","a").write("%s\t%s\tsuperseded by vertical flow + example locus figure (figS_ancestry_flow_example)\n"%(datetime.date.today(),f))
fig.savefig(OUT+"figs/figS_ancestry_flow_example.png",dpi=300); fig.savefig(OUT+"figs/figS_ancestry_flow_example.pdf"); print("done")