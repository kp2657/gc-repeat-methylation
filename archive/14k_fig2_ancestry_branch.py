# 14g: A flow, B per-ancestry volcano, C meta volcano, D example, E-H feature profile by stage (floor 0.01); three panels (A flow, B volcano, C example by ancestry, no fitted curve); relaxed >=2 lengths: figure with A = vertical flow chart (variable repeats -> ancestry-replicated set) and B = example locus chr8:688271 (CCCCG), flank methylation vs repeat length by ancestry group.
import os,sys,shutil,datetime; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT
import numpy as np,pandas as pd,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.gridspec import GridSpec
from figlib import *
BLUE="#0072B2"; SKY="#56B4E9"; GRN="#009E73"; PUR="#CC79A7"; DELTA=float(os.environ.get("FLOOR","0.01")); J=4893
COL={"afr":"#0072B2","eur":"#009E73","amr":"#CC79A7","eas":"#56B4E9","sas":"#555555"}; G=list(COL)
oc=pd.read_csv(OUT+"fig1/outlier_calls_v4.csv"); M=pd.read_csv(OUT+"fig1/allele_anc_meta_cr2.csv",index_col="idx"); s2=M[(M.q0<0.05)&(M.eff_m.abs()>=DELTA)]; s3=s2[s2.agree]; N=[oc.idx.nunique(),len(M),len(s2),len(s3)]; print("counts",N)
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
from matplotlib.patches import Patch
nfdr=int((M.q0<0.05).sum()); N5=[N[0],N[1],nfdr,N[2],N[3]]; print("steps",N5,"floor",DELTA)
steps=[("Variable repeats",N5[0]),("Testable in ≥ 2 groups",N5[1]),("Significant (FDR 5%)",N5[2]),("Change ≥ %g"%DELTA,N5[3]),("Replicated across groups",N5[4])]
rules=["Fit in ≥ 2 groups,@≥ 2 lengths","FDR 5%","|change| ≥ %g"%DELTA,"≥ 2 groups |z| > 2,@none opposite"]
fig=plt.figure(figsize=(7.6,10.4)); gsT=GridSpec(1,2,figure=fig,width_ratios=[1.3,2.2],wspace=0.14,left=0.01,right=0.99,top=0.962,bottom=0.325)
ax=fig.add_subplot(gsT[0]); ax.set_xlim(0,100); ax.set_ylim(0,100); ax.axis("off")
n=len(steps); bh=8.0; bw=62.0; gap=6.0
for i,(lab,cnt) in enumerate(steps):
    y0=100-(i+1)*bh-i*gap; last=(i==n-1)
    ax.add_patch(FancyBboxPatch((0,y0),bw,bh,boxstyle="round,pad=0,rounding_size=1.5",fc="#D9D9D9" if last else "#F2F2F2",ec="#333333" if last else "#8C8C8C",lw=0.7))
    ax.text(bw/2,y0+bh*0.66,format(cnt,","),ha="center",va="center",fontsize=8,fontweight="bold"); ax.text(bw/2,y0+bh*0.27,lab,ha="center",va="center",fontsize=7)
    if i<n-1:
        ax.annotate("",xy=(bw/2,y0-gap+0.4),xytext=(bw/2,y0-0.4),arrowprops=dict(arrowstyle="-|>",color="#555555",lw=0.8,shrinkA=0,shrinkB=0))
        ax.text(bw/2+3,y0-gap/2,rules[i].replace("@",chr(10)),ha="left",va="center",fontsize=7,color="#444444",linespacing=1.25)

_F=pd.read_csv(OUT+"fig1/rep_step_graded_final.csv"); _ns=int((_F.cls=="step_off").sum()); _ng=int((_F.cls=="graded").sum()); _nu=N5[4]-_ns-_ng
_y0=100-n*bh-(n-1)*gap; _cw=31.0; _ch=17.0; _cy=_y0-gap-_ch-1.5
_kids=[(_ns,"Step-off","#0072B2","#DCEBF5"),(_ng,"Graded","#E69F00","#FBEBCB"),(_nu,"Not called@(poor fit, few lengths)","#8C8C8C","#F2F2F2")]
for _k,(_c,_l,_ec,_fc) in enumerate(_kids):
    _x=_k*(100-_cw)/2.0
    ax.add_patch(FancyBboxPatch((_x,_cy),_cw,_ch,boxstyle="round,pad=0,rounding_size=1.5",fc=_fc,ec=_ec,lw=0.9))
    ax.text(_x+_cw/2,_cy+_ch*0.70,format(_c,","),ha="center",va="center",fontsize=8,fontweight="bold")
    ax.text(_x+_cw/2,_cy+_ch*0.30,_l.replace("@",chr(10)),ha="center",va="center",fontsize=7,linespacing=1.2)
    ax.annotate("",xy=(_x+_cw/2,_cy+_ch+0.4),xytext=(bw/2,_y0-0.4),arrowprops=dict(arrowstyle="-|>",color="#555555",lw=0.8,shrinkA=0,shrinkB=0))
right=gsT[1].subgridspec(3,1,height_ratios=[1.05,0.9,1.3],hspace=0.42)
# B: per-ancestry volcano (the tests that feed the meta-analysis)
aa=pd.read_csv(OUT+"fig1/allele_anc_all_cr2_compat.csv"); aa=aa[aa.idx.isin(M.index)&np.isfinite(aa.z)&(aa.se>0)].copy(); aa["eff"]=aa.beta*(aa.len_p95-aa.len_p05); aa["az"]=aa.z.abs().clip(lower=0.3)
sb=right[0].subgridspec(2,3,hspace=0.55,wspace=0.16); bax=[]
for i,g in enumerate(G):
    a_=fig.add_subplot(sb[i//3,i%3],sharex=bax[0] if bax else None,sharey=bax[0] if bax else None); bax.append(a_); t=aa[aa.anc==g]; hi=(t.az>2)&(t.eff.abs()>=DELTA)
    a_.scatter(t.eff[~hi],t.az[~hi],s=1.5,color="#BBBBBB",alpha=0.5,lw=0,rasterized=True); a_.scatter(t.eff[hi],t.az[hi],s=2,color=COL[g],alpha=0.7,lw=0,rasterized=True)
    a_.set_yscale("log"); a_.set_xlim(-0.35,0.35); a_.set_title("%s (%s loci)"%(g.upper(),format(len(t),",")),loc="left",fontsize=8)
    for s_ in ("top","right"): a_.spines[s_].set_visible(False)
    if i in (0,3): a_.set_ylabel("|z|")
    else: a_.tick_params(labelleft=False)
    if i>=2: a_.set_xlabel("Change")
    else: a_.tick_params(labelbottom=False)
# C: meta-analysis volcano
cv=fig.add_subplot(right[1]); Z=M.z_m.abs().clip(lower=0.3); fin=M.index.isin(s3.index); pos=M.eff_m>0
cv.scatter(M.eff_m[~fin],Z[~fin],s=3,color="#BBBBBB",alpha=0.5,lw=0,rasterized=True)
cv.scatter(M.eff_m[fin&pos],Z[fin&pos],s=5,color="#0072B2",lw=0,rasterized=True,label="Longer = more methylated (%d)"%int((fin&pos).sum()))
cv.scatter(M.eff_m[fin&~pos],Z[fin&~pos],s=5,color="#CC79A7",lw=0,rasterized=True,label="Longer = less methylated (%d)"%int((fin&~pos).sum()))
zf=M.z_m.abs()[M.q0<0.05].min(); cv.axhline(zf,color="#555555",lw=0.6,ls="--",label="FDR 5%"); [cv.axvline(s_*DELTA,color="#555555",lw=0.6,ls=":") for s_ in (-1,1)]
cv.plot([],[],color="#555555",lw=0.6,ls=":",label="|change| = %g"%DELTA)
cv.set_yscale("log"); cv.set_xlabel("Methylation change (meta-analysis)"); cv.set_ylabel("Meta-analysis |z|")
cv.legend(frameon=False,fontsize=7,loc="lower right",borderaxespad=0.2,handletextpad=0.3)
for s_ in ("top","right"): cv.spines[s_].set_visible(False)
# D: example locus
sd=right[2].subgridspec(2,3,hspace=0.50,wspace=0.14); rng=np.random.default_rng(1); axs=[]
for i,g in enumerate(G):
    a_=fig.add_subplot(sd[i//3,i%3],sharey=axs[0] if axs else None); axs.append(a_)
    m=keep&(ac==g)&np.isfinite(ln)&np.isfinite(fr); x=ln[m]; y=fr[m]
    sel_=rng.choice(len(x),min(2500,len(x)),replace=False); a_.scatter(x[sel_],y[sel_],s=2,color=COL[g],alpha=0.08,lw=0,rasterized=True); xr=np.round(x).astype(int)
    for v in np.unique(xr):
        k=xr==v
        if k.sum()>=20: mu=y[k].mean(); se=y[k].std(ddof=1)/np.sqrt(k.sum()); a_.errorbar(v,mu,yerr=1.96*se,fmt="o",ms=2.5,color=COL[g],ecolor=COL[g],elinewidth=0.6,capsize=0,zorder=3)
    a_.set_xlim(0,105); a_.set_ylim(0.2,0.95); a_.set_title("%s (n = %s)"%(g.upper(),format(len(x),",")),loc="left",fontsize=8)
    for s_ in ("top","right"): a_.spines[s_].set_visible(False)
    if i in (0,3): a_.set_ylabel("Flank methylation")
    else: a_.tick_params(labelleft=False)
    if i>=2: a_.set_xlabel("Repeat length (units)")
    else: a_.tick_params(labelbottom=False)
lg=fig.add_subplot(sd[1,2]); lg.axis("off")
lg.text(0,0.95,"chr8:688,271"+chr(10)+"CCCCG repeat",fontsize=8,fontweight="bold",va="top",transform=lg.transAxes)
# E-H: feature profile by stage
Ft=pd.read_csv(OUT+"fig1/locus_features_by_idx.csv").set_index("idx").loc[M.index]
sg=M.q0<0.05; dl=sg&(M.eff_m.abs()>=DELTA); rp=dl&M.agree
stg=[("Testable",np.ones(len(M),bool),"#D9D9D9"),("Significant",sg.values,"#A6A6A6"),("Change ≥ %g"%DELTA,dl.values,"#6E6E6E"),("Replicated",rp.values,"#0072B2")]
print("stage n",[int(s_[1].sum()) for s_ in stg])
gsB=GridSpec(1,4,figure=fig,left=0.075,right=0.99,top=0.225,bottom=0.060,width_ratios=[1.15,1.0,1.1,1.7],wspace=0.62)
isl=Ft.island_x.values; prm=Ft.promoter_x.values
cats=[("Promoter +"+chr(10)+"island",isl&prm),("CpG island",isl),("Promoter",prm)]
e=fig.add_subplot(gsB[0]); bwid=0.19
for k,(nm,msk,col) in enumerate(stg):
    e.bar(np.arange(3)+(k-1.5)*bwid,[100*c[1][msk].mean() for c in cats],bwid*0.92,color=col,label=nm)
e.set_xticks(range(3)); e.set_xticklabels([c[0] for c in cats],rotation=35,ha="right"); e.set_ylabel("% of repeats"); e.legend(frameon=False,fontsize=7,loc="lower center",bbox_to_anchor=(0.5,1.0),ncol=2,columnspacing=0.8,handlelength=1.0,handletextpad=0.4)
f_=fig.add_subplot(gsB[1]); rep=rp.values; oth=~rep
for k,(nm,c) in enumerate(cats):
    a1=(c&rep).sum(); b1=(~c&rep).sum(); c1=(c&oth).sum(); d1=(~c&oth).sum(); orr=(a1*d1)/(b1*c1); se=np.sqrt(1/a1+1/b1+1/c1+1/d1)
    f_.errorbar(orr,k,xerr=[[orr-orr*np.exp(-1.96*se)],[orr*np.exp(1.96*se)-orr]],fmt="o",color="black",ms=3,elinewidth=0.8,capsize=0); f_.text(1.04,k,"%.2f"%orr,transform=f_.get_yaxis_transform(),va="center",fontsize=7); print("OR",nm.replace(chr(10)," "),round(orr,2),round(orr*np.exp(-1.96*se),2),round(orr*np.exp(1.96*se),2))
f_.axvline(1,color="#777777",lw=0.6,ls="--"); f_.set_yticks(range(3)); f_.set_yticklabels([c[0] for c in cats]); f_.set_ylim(2.6,-0.6); f_.set_xscale("log"); f_.set_xticks([0.25,0.5,1,2]); f_.set_xticklabels(["0.25","0.5","1","2"]); f_.minorticks_off(); f_.set_xlabel("Odds ratio for replicated"+chr(10)+"(vs other testable; 95% CI)")
sz=Ft.msize.clip(upper=6).values; g_=fig.add_subplot(gsB[2]); bins=[2,3,4,5,6]
for k,(nm,msk,col) in enumerate(stg): g_.bar(np.arange(5)+(k-1.5)*bwid,[100*(sz[msk]==b_).mean() for b_ in bins],bwid*0.92,color=col)
g_.set_xticks(range(5)); g_.set_xticklabels(["2","3","4","5","6+"]); g_.set_xlabel("Motif size (bp)"); g_.set_ylabel("% of repeats")
top=Ft.motif.value_counts().index[:10]; h_=fig.add_subplot(gsB[3])
for k,(nm,msk,col) in enumerate(stg): h_.bar(np.arange(10)+(k-1.5)*bwid,[100*(Ft.motif.values[msk]==t_).mean() for t_ in top],bwid*0.92,color=col)
h_.set_xticks(range(10)); h_.set_xticklabels(list(top),rotation=45,ha="right"); h_.set_xlabel("Motif unit (top 10)"); h_.set_ylabel("% of repeats")
for a_ in (e,f_,g_,h_):
    for s_ in ("top","right"): a_.spines[s_].set_visible(False)
pa=bax[0].get_position(); pc=cv.get_position(); pd_=axs[0].get_position(); pe=e.get_position(); pf=f_.get_position(); pg=g_.get_position(); ph=h_.get_position()
for t_,x_,y_ in (("A",0.005,0.985),("B",pa.x0-0.055,pa.y1+0.012),("C",pc.x0-0.055,pc.y1+0.012),("D",pd_.x0-0.055,pd_.y1+0.022),("E",pe.x0-0.06,0.258),("F",pf.x0-0.09,0.258),("G",pg.x0-0.06,0.258),("H",ph.x0-0.06,0.258)): fig.text(x_,y_,t_,fontsize=10,fontweight="bold")
for ex,kw in (("png",dict(dpi=300)),("pdf",{})): fig.savefig(OUT+"figs/fig2_ancestry_meta_f025_branch."+ex,**kw)
print("done")
