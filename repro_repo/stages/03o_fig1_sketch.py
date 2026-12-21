import re
# 03f: Fig 1 on the NEW loci universe (single-screen output via 00z bridge + gcrich build table + 02b TSS/UTR distances). Derived from 03e; RepeatMasker row dropped (decision 2026-12-14).
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT,THRESH
import fontguard  # registers Nimbus Sans from stages/fonts; raises if missing
# Figure 1 (combined): A funnel, B variability filter, C outlier-rule schematic, D real example loci, E class within 1 kb, F paired features, G forest.
import os,sys,json,numpy as np,pandas as pd
pass; from figlib import *
from matplotlib.colors import LogNorm
from matplotlib.gridspec import GridSpec,GridSpecFromSubplotSpec
from matplotlib.patches import FancyBboxPatch
BAND="#CC79A7"
C=OUT+"draft_robust/"; FIG=OUT+"figs/draft_fig1_ml2_2026-12-18/"; os.makedirs(FIG,exist_ok=True)
exec(open(HERE+"features_lib.py").read())
P=IN+"trgt_parsed/"
res={}
NEWD=os.environ.get("FIG1_NEW",C+"fig1_new/"); BEDP=os.environ["FIG1_BED"]  # bridge output dir (00z) and the genotyping BED
u=pd.read_csv(NEWD+"outlier_calls_v4.csv"); fl=pd.read_csv(NEWD+"variable_repeat_flags.csv"); assert (u.idx.values==fl.bed_idx.values).all()
B=pd.read_csv(BEDP,sep=chr(9),header=None,usecols=[0,1,2],names=["chrom","start_0based","end_1based"]).iloc[u.idx.values].reset_index(drop=True)
g0=pd.read_csv(os.environ["FIG1_LOCUS_TABLE"],sep=chr(9)).drop_duplicates(["chrom","start_0based","end_1based"]); td=pd.read_csv(OUT+"fig1/locus_annotation_dist.csv"); g0=g0.merge(pd.read_csv(OUT+"fig1/locus_catalog_features.csv").drop_duplicates("LocusId").rename(columns={"GencodeGeneName":"gene"}),on="LocusId",how="left")
m=B.merge(g0,on=["chrom","start_0based","end_1based"],how="left").merge(td,on=["chrom","start_0based","end_1based"],how="left")
m["MotifSize"]=m.CanonicalMotif.fillna("").str.len(); m["RepeatMaskerIntervals"]=np.nan; m["idx"]=np.arange(len(m))
dd=pd.DataFrame({"island":m.cpgi_distance_bp.values,"TSS":m.TSS_dist.values,"5' UTR":m.UTR5_dist.values}); yF=u["outlier"].values.astype(bool); F,islF,tssF,utrF=features(m,dd); F.pop("No RepeatMasker overlap",None)
# reproducible Variable set (00_variable_set.py): SD >= 1 repeat unit or ≥0.2% outlier alleles of alleles (Tukey fences)
fin0=pd.DataFrame({"idx":np.arange(len(m))}); vm=fl.variable.values.astype(bool); N_VAR=int(fl.variable.sum())
def cls_of(isl_,tss_,utr_): return np.select([tss_&isl_,tss_&~isl_,isl_&~tss_,utr_&~tss_&~isl_],["promoter + island","promoter only (TSS)","island only","5' UTR only"],"no feature within 1 kb")
ORDER_C=["promoter + island","promoter only (TSS)","island only","5' UTR only","no feature within 1 kb"]
mfull=m; m=m[vm].reset_index(drop=True); isl=np.asarray(islF,bool)[vm]; tss=np.asarray(tssF,bool)[vm]; utr=np.asarray(utrF,bool)[vm]; y=yF[vm]
for nm_,msk in [("Variable repeats",np.ones(len(y),bool)),("Outlier repeats",y)]:
    cc=pd.Series(cls_of(isl[msk],tss[msk],utr[msk])).value_counts(); res[nm_]=dict({k:int(cc.get(k,0)) for k in ORDER_C},n=int(msk.sum()))
di0=dd.iloc[fin0.idx.values].reset_index(drop=True); assert np.array_equal(di0["island"].values<=1000,np.asarray(islF,bool)),"island alignment"
isl0=(di0["island"].values==0)[vm]; cpgm=np.array(["CG" in (s_+s_) for s_ in mfull.CanonicalMotif.values])[vm]
print("variable loci analysed",len(y),"outlier",int(y.sum()),"variable by rule",N_VAR)
# ---- screened-set features (stage-1 loci merged with the GC-rich catalog table)
S=mfull.copy(); S["s"]=S.start_0based; S["e"]=S.end_1based  # screened set = every locus with data in the new single-screen universe
sc_isl=sc_tss=np.nan
def props(msize,size,pure,inter):
    r={}
    for k in [2,3,4,5]: r[("Motif size","%d bp"%k)]=(msize==k).mean()*100
    r[("Motif size","6+ bp")]=(msize>=6).mean()*100
    for lab,lo,hi in [("≤ 15",0,15),("16–30",16,30),("31–60",31,60),("> 60",61,10**9)]: r[("Reference length (bp)",lab)]=((size>=lo)&(size<=hi)).mean()*100
    r[("Repeat purity","pure")]=(pure>=1.0).mean()*100; r[("Repeat purity","interrupted")]=(pure<1.0).mean()*100
    r[("Genomic element","intergenic")]=inter.mean()*100
    return r
mm=S.GencodeGeneRegion.notna(); pS=props(S.CanonicalMotif[mm].str.len().values,S.ReferenceRegionSize[mm].values,S.ReferenceRepeatPurity[mm].values,(S.GencodeGeneRegion[mm]=="intergenic").values)
ms=m.CanonicalMotif.str.len().values; sz=m.ReferenceRegionSize.values; pu=m.ReferenceRepeatPurity.values; it=(m.GencodeGeneRegion.values=="intergenic")
pV=props(ms,sz,pu,it); pO=props(ms[y],sz[y],pu[y],it[y])
pS[("Genomic element","CpG island intersecting")]=(S.cpgi_distance_bp==0).mean()*100
pV[("Genomic element","CpG island intersecting")]=isl0.mean()*100; pO[("Genomic element","CpG island intersecting")]=isl0[y].mean()*100
dS_=S.cpgi_distance_bp.values; pS[("Genomic element","CpG island 1 kb only")]=((dS_>0)&(dS_<1000)).mean()*100
pV[("Genomic element","CpG island 1 kb only")]=(isl&~isl0).mean()*100; pO[("Genomic element","CpG island 1 kb only")]=(isl&~isl0)[y].mean()*100
cm_S=np.array(["CG" in (s_+s_) for s_ in S.CanonicalMotif.fillna("").values])
for P_,a_ in [(pS,cm_S.mean()*100),(pV,cpgm.mean()*100),(pO,cpgm[y].mean()*100)]: P_[("Motif CpG","has CpG")]=a_; P_[("Motif CpG","no CpG")]=100-a_
pd.DataFrame({"Screened":pS,"Variable":pV,"Outlier":pO}).round(1).to_csv(C+"tables/TableS6_feature_proportions_by_set.csv")
# ---- figure
fig=plt.figure(figsize=(11.0,21.0)); gs=GridSpec(4,1,figure=fig,height_ratios=[2.5,1.4,1.1,1.5],hspace=0.30,left=0.03,right=0.985,bottom=0.07,top=0.985); blk=GridSpecFromSubplotSpec(4,2,subplot_spec=gs[0],width_ratios=[1,3.6],wspace=0.22,hspace=0.55)
# A vertical funnel
cgv=GridSpecFromSubplotSpec(1,2,subplot_spec=blk[0,1],wspace=0.25); dgv=GridSpecFromSubplotSpec(1,2,subplot_spec=blk[1,1],wspace=0.25)
axA=fig.add_subplot(blk[:,0]); axA.set_xlim(0,100); axA.set_ylim(0,100); axA.axis("off")
SC=pd.read_csv(os.environ["FIG1_SCREEN"]); SC=SC[SC.n_alleles>0]
N_SCR=len(SC); _o=SC.outlier.astype(bool); _v=SC.variable.astype(bool)
N_OUT=int(_o.sum()); N_RAW=int(SC.outlier_raw.astype(bool).sum()); N_BOTH=int((_o&_v).sum()); N_CORE=int(SC.variable_core.astype(bool).sum()); NMINF=int(SC[SC.outlier_raw.astype(bool)].min_far.max())
NP=len(open(os.environ["FIG1_A0"]+"/persons.txt").read().split())
f_=lambda n: format(int(n),",")
def box(x0,y0,w,h,c_,tc,n,l,fs=8):
    axA.add_patch(FancyBboxPatch((x0,y0),w,h,boxstyle="round,pad=0,rounding_size=1.2",fc=c_,ec="none"))
    axA.text(x0+w/2,y0+h*0.64,n,ha="center",va="center",fontsize=fs,fontweight="bold",color=tc); axA.text(x0+w/2,y0+h*0.27,l,ha="center",va="center",fontsize=fs,color=tc)
def arr(x,ya,yb): axA.annotate("",xy=(x,yb),xytext=(x,ya),arrowprops=dict(arrowstyle="-|>",color="#333333",lw=0.9))
bh=10.0
_rc=open(os.environ["FIG1_RECEIPTS"]).read(); _big=[int(x.replace(",","")) for x in re.findall(r"\d[\d,]{6,}",_rc)]; _NCAT=max(_big); _NGC=int(len(pd.read_csv(os.environ["FIG1_FLAGS"],sep=chr(9),usecols=["motif_gc"])))
import matplotlib.colors as _mc
GRYL=tuple(1-(1-c)*0.45 for c in _mc.to_rgb(GRY))
REDL=tuple(1-(1-c)*0.30 for c in _mc.to_rgb("#D62728"))
box(0,90,62,bh,GRYL,"k",f_(_NCAT),"TRExplorer catalog"); arr(31,90-0.4,85+0.4); axA.text(66,87.5,"motif GC ≥ 75%",ha="left",va="center",fontsize=8,color="#333333")
box(0,75,62,bh,GRYL,"k",f_(_NGC),"GC-rich repeats"); arr(31,75-0.4,70+0.4); axA.text(66,72.5,"mappability ≥ 0.8,\nmotif length ≥ 2",ha="left",va="center",fontsize=8,color="#333333")
box(0,60,62,bh,REDL,"k",f_(N_SCR),"Screened repeats"); pass






import math
from matplotlib.patches import Circle
_nv,_no,_nb=int(_v.sum()),int(_o.sum()),N_BOTH
_rv,_ro=math.sqrt(_nv/math.pi),math.sqrt(_no/math.pi)
def _ov(d):
    if d>=_rv+_ro: return 0.0
    if d<=abs(_rv-_ro): return math.pi*min(_rv,_ro)**2
    a=_rv**2*math.acos((d*d+_rv**2-_ro**2)/(2*d*_rv))+_ro**2*math.acos((d*d+_ro**2-_rv**2)/(2*d*_ro))
    return a-0.5*math.sqrt((-d+_rv+_ro)*(d+_rv-_ro)*(d-_rv+_ro)*(d+_rv+_ro))
_lo,_hi=abs(_rv-_ro),_rv+_ro
for _ in range(80):
    _m=(_lo+_hi)/2
    if _ov(_m)>_nb: _lo=_m
    else: _hi=_m
_d=(_lo+_hi)/2
_ins=axA.inset_axes([0,19,62,19.6],transform=axA.transData); _ins.set_aspect("equal"); _ins.axis("off")
_ins.add_patch(Circle((0,0),_rv,fc="#0072B2",ec="none",alpha=0.55)); _ins.add_patch(Circle((_d,0),_ro,fc=ORG,ec="none",alpha=0.55))
_ins.set_xlim(-_rv*1.02,_d+_ro*1.02); _ins.set_ylim(-_rv*1.55,_rv*1.3)
_ins.text(-_rv*0.35,0,f_(_nv-_nb),ha="center",va="center",fontsize=8)
_ins.annotate(f_(_nb),xy=(((_d-_ro)+_rv)/2,-_rv*0.25),xytext=(((_d-_ro)+_rv)/2,-_rv*1.0),ha="center",va="top",fontsize=7,arrowprops=dict(arrowstyle="-",lw=0.5,color="#333333"))
_ins.text((_rv+_d+_ro)/2+_ro*0.05,0,f_(_no-_nb),ha="center",va="center",fontsize=8)
_ins.text(0,_rv*1.1,"Variable"+chr(10)+"("+f_(_nv)+")",ha="center",va="bottom",fontsize=8,fontweight="bold",color="#0072B2")
_ins.text(_d,_rv*1.1,"Outlier"+chr(10)+"("+f_(_no)+")",ha="center",va="bottom",fontsize=8,fontweight="bold",color=ORG)
_chA=SC.chrom.astype(str).str.replace("chr","",regex=False)
_autA=_chA.isin([str(q) for q in range(1,23)])
import math
from matplotlib.patches import Circle
_nvA,_noA,_nbA=int((_v&_autA).sum()),int((_o&_autA).sum()),int((_v&_o&_autA).sum())
_rvA,_roA=math.sqrt(_nvA/math.pi),math.sqrt(_noA/math.pi)
def _ovA(d):
    if d>=_rvA+_roA: return 0.0
    if d<=abs(_rvA-_roA): return math.pi*min(_rvA,_roA)**2
    a=_rvA**2*math.acos((d*d+_rvA**2-_roA**2)/(2*d*_rvA))+_roA**2*math.acos((d*d+_roA**2-_rvA**2)/(2*d*_roA))
    return a-0.5*math.sqrt((-d+_rvA+_roA)*(d+_rvA-_roA)*(d-_rvA+_roA)*(d+_rvA+_roA))
_loA,_hiA=abs(_rvA-_roA),_rvA+_roA
for _ in range(80):
    _mA=(_loA+_hiA)/2
    if _ovA(_mA)>_nbA: _loA=_mA
    else: _hiA=_mA
_dA=(_loA+_hiA)/2
_insA=axA.inset_axes([0,-7,62,19.6*_rvA/_rv],transform=axA.transData); _insA.set_aspect("equal"); _insA.axis("off")
_insA.add_patch(Circle((0,0),_rvA,fc="#0072B2",ec="none",alpha=0.55)); _insA.add_patch(Circle((_dA,0),_roA,fc=ORG,ec="none",alpha=0.55))
_insA.set_xlim(-_rvA*1.02,_dA+_roA*1.02); _insA.set_ylim(-_rvA*1.55,_rvA*1.3)
_insA.text(-_rvA*0.35,0,f_(_nvA-_nbA),ha="center",va="center",fontsize=8)
_insA.annotate(f_(_nbA),xy=(((_dA-_roA)+_rvA)/2,-_rvA*0.25),xytext=(((_dA-_roA)+_rvA)/2,-_rvA*1.0),ha="center",va="top",fontsize=7,arrowprops=dict(arrowstyle="-",lw=0.5,color="#333333"))
_insA.text((_rvA+_dA+_roA)/2+_roA*0.05,0,f_(_noA-_nbA),ha="center",va="center",fontsize=8)
_insA.text(0,_rvA*1.1,"Variable"+chr(10)+"("+f_(_nvA)+")",ha="center",va="bottom",fontsize=8,fontweight="bold",color="#0072B2")
_insA.text(_dA,_rvA*1.1,"Outlier"+chr(10)+"("+f_(_noA)+")",ha="center",va="bottom",fontsize=8,fontweight="bold",color=ORG)
axA.annotate("",xy=(31,15.3),xytext=(31,19.3),arrowprops=dict(arrowstyle="-|>",color="#333333",lw=0.9)); axA.text(34.5,17.3,"autosomes",ha="left",va="center",fontsize=8,color="#333333")
fig.canvas.draw(); _rr=fig.canvas.get_renderer()
def _hdr(ins,name):
    for tx in ins.texts:
        if tx.get_text().startswith(name):
            b=tx.get_window_extent(_rr); p=axA.transData.inverted().transform([(b.x0,b.y0),(b.x1,b.y1)]); return (p[0][0]+p[1][0])/2,max(p[0][1],p[1][1])
_xv,_yv=_hdr(_ins,"Variable"); _xo,_yo=_hdr(_ins,"Outlier")
arr(_xv,60-0.4,_yv+0.6); arr(_xo,60-0.4,_yo+0.6)
axA.text(_xv-1.2,50,"spread \u2265 1 unit;"+chr(10)+"\u2265 4 lengths,"+chr(10)+"each \u2265 3 alleles",ha="right",va="center",fontsize=7,color="#333333",linespacing=1.1)
axA.text(_xo+1.2,50,"longest allele \u2265 5\u00d7 p90, or"+chr(10)+"empty gap \u2265 5\u00d7 bulk spread;"+chr(10)+"far-side support \u2265 1e-4"+chr(10)+"of alleles",ha="left",va="center",fontsize=7,color="#333333",linespacing=1.1)
print("venn header x",_xv,_xo)

import seaborn as sns
from scipy.ndimage import gaussian_filter
cmap_=sns.color_palette("mako_r",as_cmap=True); cmap_.set_bad("white")
# C schematic: three distributions
cg=GridSpecFromSubplotSpec(1,3,subplot_spec=blk[2,1],wspace=0.25); r3=np.random.default_rng(5); bulk=np.clip(r3.normal(10,3,70),3,19); jit=r3.uniform(-0.3,0.3,70)
med=np.median(bulk); q1,q3=np.percentile(bulk,[25,75]); iqr=q3-q1; p90s=np.percentile(bulk,90); bmax=bulk.max()
E2=46; E3=[34,40]
cases=[("Not an outlier",[24]),("Longest allele ≥ 5× the 90th pct",[E2]),("Empty gap ≥ 5× bulk spread",E3)]
axCs=[]
for i,(ttl,extra) in enumerate(cases):
    ax=fig.add_subplot(cg[i]); axCs.append(ax); ax.scatter(bulk,jit,s=12,color=GRY,lw=0)
    ax.scatter(extra,np.zeros(len(extra)),s=16,color=(GRY if i==0 else ORG),lw=0)
    ax.plot([p90s,p90s],[-0.45,0.45],color="#444444",lw=0.9,ls="--")
    ax.axvspan(med,med+iqr,color=BAND,alpha=0.35,lw=0,zorder=0); ax.plot([med,med+iqr],[-0.75,-0.75],color="k",lw=1.4)
    if i==0:
        ax.text(p90s+0.8,0.62,"90th pct",fontsize=FS,ha="left",va="center"); ax.text(med+iqr+0.8,-0.75,"bulk spread",fontsize=FS,va="center",ha="left")
    if i==1: ax.annotate("",xy=(E2,1.0),xytext=(p90s,1.0),arrowprops=dict(arrowstyle="<->",color=BLUE,lw=1)); ax.text((E2+p90s)/2,1.18,"≥ 5× the 90th pct",fontsize=FS,ha="center",va="bottom",color=BLUE)
    if i==2: ax.annotate("",xy=(E3[0],1.0),xytext=(bmax,1.0),arrowprops=dict(arrowstyle="<->",color=GRN,lw=1)); ax.text((E3[0]+bmax)/2,1.18,"≥ 5× bulk spread",fontsize=FS,ha="center",va="bottom",color=GRN)
    if i>0: ax.text(28,-1.1,"//",fontsize=FS,ha="center",va="center",bbox=dict(fc="white",ec="none",pad=0.5),clip_on=False)
    if i>0: ax.text(28,-1.1,"//",fontsize=FS,ha="center",va="center",bbox=dict(fc="white",ec="none",pad=0.5),clip_on=False)
    ax.set_ylim(-1.1,1.9); ax.set_xlim(0,50); ax.set_yticks([]); ax.set_xticks([]); ax.set_title(ttl,fontsize=FS,loc="left",pad=3)
    ax.spines[["top","right","left"]].set_visible(False)
    if i==0: ax.set_xlabel("allele length",fontsize=8,labelpad=2)
# D real example loci
gg=u  # new-universe outlier table (idx = BED row)
A0=os.environ["FIG1_A0"]; Lg=np.load(A0+"/a1.npy",mmap_mode="r"); Sh=np.load(A0+"/a2.npy",mmap_mode="r")  # stage-0 allele arrays (loci x persons, bp, -1 missing); A0 row = BED row
A0L=pd.read_csv(A0+"/loci.tsv",sep=chr(9),header=None).iloc[:,:2]; assert (A0L.iloc[:,0].values[:2000]==pd.read_csv(BEDP,sep=chr(9),header=None,usecols=[0],nrows=2000).iloc[:,0].values).all()
bd=[l.rstrip().split(chr(9)) for l in open(BEDP)]; mlen=np.array([len(b_[3].split("MOTIFS=")[1].split(";")[0].split(",")[0]) for b_ in bd])
d=pd.DataFrame({"idx":u.idx.values,"r_p90":u.r_p90.values,"gap":u.gap_up.values,"gene":mfull.gene.fillna("").values,"motif":mfull.CanonicalMotif.values}); BK={(b_[0],int(b_[1])):i_ for i_,b_ in enumerate(bd)}
exs=[BK[k_] for k_ in [("chr1",2199391),("chr3",50374353),("chr7",151341711)]]; dg=GridSpecFromSubplotSpec(1,3,subplot_spec=blk[3,1],wspace=0.3); axD0=None
for i,j in enumerate(exs):
    ax=fig.add_subplot(dg[i]); al=np.concatenate([np.asarray(Lg[j],float),np.asarray(Sh[j],float)]); al=al[np.isfinite(al)&(al>0)]/mlen[j]
    bins=np.linspace(al.min(),al.max()+1e-9,45) if al.max()-al.min()>45 else np.arange(np.floor(al.min())-0.5,np.ceil(al.max())+1.5,1)
    ax.hist(al,bins=bins,color=GRY,edgecolor="white",linewidth=0.2); ax.set_yscale("log"); ax.set_ylim(0.25,len(al)*3); p90=np.percentile(al,90); r=d.loc[d.idx==j].iloc[0]; ax.axvline(p90,color="#444444",ls="--",lw=0.8)
    md=np.median(al); a1,a3=np.percentile(al,[25,75]); sc=max(a3-a1,1.0); ax.axvspan(md,md+sc,color=BAND,alpha=0.4,lw=0,zorder=3)
    if i==1: ax.annotate("",xy=(al.max(),4),xytext=(p90,4),arrowprops=dict(arrowstyle="<->",color=BLUE,lw=1)); ax.text((al.max()+p90)/2,25,"%.0f× the 90th pct"%r.r_p90,ha="center",va="bottom",fontsize=FS,color=BLUE)
    if i==2: srt=np.sort(al[al>md]); allv=np.concatenate([[md],srt]); gi=np.diff(allv).argmax(); ax.annotate("",xy=(allv[gi+1],4),xytext=(allv[gi],4),arrowprops=dict(arrowstyle="<->",color=GRN,lw=1)); ax.text(allv[gi],25,"%.0f× spread"%r.gap,ha="left",va="bottom",fontsize=FS,color=GRN)
    ax.text(0,1.03,"$\\it{%s}$, %s repeat"%(r.gene,r.motif),transform=ax.transAxes,fontsize=FS,va="bottom")
    ax.tick_params(labelsize=FS,length=2); ax.spines[["top","right"]].set_visible(False); ax.set_xlabel("length (repeat units)",fontsize=8,labelpad=3)
    if i==0: ax.set_ylabel("alleles (log scale)",fontsize=8,labelpad=3); axD0=ax; ax.plot([],[],color="#444444",ls="--",lw=0.8,label="90th pct"); ax.plot([],[],color=BAND,lw=6,alpha=0.5,label="bulk spread"); ax.legend(frameon=False,fontsize=FS,loc="upper right",handlelength=1.2)
# tests for starred features
from scipy.stats import fisher_exact
def ft(mask):
    a=int(mask[y].sum()); b=int(y.sum())-a; c=int(mask[~y].sum()); d=int((~y).sum())-c
    orr,p=fisher_exact([[a,b],[c,d]]); se=np.sqrt(1/a+1/b+1/c+1/d); return orr,p,orr*np.exp(-1.96*se),orr*np.exp(1.96*se),a
isl_=np.asarray(isl,bool); tss_=np.asarray(tss,bool)
T={"Promoter + island":ft(isl_&tss_),"CpG island within 1 kb":ft(isl_),"TSS within 1 kb":ft(tss_),"CpG island intersecting":ft(isl0),"CpG island within 1 kb, not intersecting":ft(isl_&~isl0),"CpG in repeat motif":ft(cpgm)}
pd.DataFrame([dict(feature=k,OR=v[0],lo=v[2],hi=v[3],p_fisher=v[1],n_outlier_with=v[4]) for k,v in T.items()]).to_csv(C+"tables/TableS7_feature_tests.csv",index=False)
print("intersect n",int(isl0.sum()),"of",len(isl0),"| within1kb",int(isl_.sum()),"| CpG motif n",int(cpgm.sum()))
print({k:(round(v[0],2),v[1],v[4]) for k,v in T.items()})
# promoter / island INTERSECTION (09_promoter_island.py): promoter = RefSeq NM_ TSS -1000/+100 (strand-aware); island = UCSC CpG island
Q=pd.read_csv(C+"fig1/locus_promoter_island.csv"); Q["chrom"]=Q.chrom.astype(str)
def flags(df):
    k=df[["chrom","start_0based","end_1based"]].copy(); k["chrom"]=k.chrom.astype(str); k=k.merge(Q,how="left",on=["chrom","start_0based","end_1based"])
    return k.island_intersect.fillna(False).values.astype(bool),k.promoter_intersect.fillna(False).values.astype(bool)
Sg=S[S.start_0based.notna()].reset_index(drop=True); iS,prS=flags(Sg); iV,prV=flags(m)
ordE=["Promoter + island","Promoter only","Island only","Neither"]
def cl4(i_,p_): return np.select([p_&i_,p_&~i_,i_&~p_],ordE[:3],ordE[3])
res2={"Screened repeats":pd.Series(cl4(iS,prS)).value_counts(),"Variable repeats":pd.Series(cl4(iV,prV)).value_counts(),"Outlier repeats":pd.Series(cl4(iV[y],prV[y])).value_counts()}
print("class counts",{k:res2[k].to_dict() for k in res2},"screened rows",len(Sg))
from scipy.stats import fisher_exact
def fish(x,y_):
    a_=(x&y_).sum();b_=(x&~y_).sum();c_=(~x&y_).sum();e_=(~x&~y_).sum(); o_,p_=fisher_exact([[a_,b_],[c_,e_]]); se=np.sqrt(1/a_+1/b_+1/c_+1/e_); return o_,p_,o_*np.exp(-1.96*se),o_*np.exp(1.96*se),int(a_)
T2={"Promoter + island":fish(iV&prV,y),"CpG island":fish(iV,y),"Promoter":fish(prV,y)}; print("tests",T2)
pd.DataFrame(T2,index=["OR","p_fisher","ci_lo","ci_hi","n_outliers_with"]).T.to_csv(C+"tables/TableS7_feature_tests.csv")
for P_,(i_,p_) in [(pS,(iS,prS)),(pV,(iV,prV)),(pO,(iV[y],prV[y]))]:
    P_[("Genomic element","CpG island intersecting")]=i_.mean()*100; P_[("Genomic element","Promoter")]=p_.mean()*100; P_[("Genomic element","Promoter + island")]=(i_&p_).mean()*100
# E paired bars (three intersection sets) | F forest   (one row)
rowg=GridSpecFromSubplotSpec(1,4,subplot_spec=gs[1],wspace=0.55)
# density of variable repeats on the two outlier criteria (no outlier colouring)
axDen=fig.add_subplot(rowg[0])
_scr=pd.read_csv(os.environ["FIG1_SCREEN"]).set_index("bed_idx").loc[u.idx.values]; _ok=np.ones(len(_scr),bool)  # single-screen stats, row-aligned with the universe
_per=pd.read_csv(os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/robust_spread_per_locus_2026-12-16.csv")).set_index("bed_idx"); _sd=_scr.sd_units.values.astype(float); _na=_scr.n_alleles.values.astype(float); _po=np.zeros(len(_sd)); _nz=np.zeros(len(_sd))
_THR_PCT=0.2; _xi=_per.sigma_iqr.reindex(u.idx.values).fillna(0).values; _ym=_per.sigma_mad.reindex(u.idx.values).fillna(0).values; _isvar=_scr.variable.values.astype(bool); print("screened plotted",len(_sd),"variable",int(_isvar.sum()),"IQR>=1",int((_xi>=1).sum()),"MAD>=1",int((_ym>=1).sum()))
xs_=np.log10(np.clip(_xi,0.01,None)); ys_=np.log10(np.clip(_ym,0.01,None))
XR=[-2,2.4]; YR=[-2,2.0]
Hc2,_a,_b=np.histogram2d(xs_,ys_,bins=[90,90],range=[XR,YR]); Hs2=gaussian_filter(Hc2,1.0)
im2=axDen.imshow(np.ma.masked_less(Hs2.T,0.3),origin="lower",extent=(XR[0],XR[1],YR[0],YR[1]),aspect="auto",cmap=cmap_,norm=LogNorm(vmin=0.3,vmax=Hs2.max()),interpolation="bilinear",zorder=2)
from matplotlib.colors import to_rgb
_gx=np.linspace(XR[0],XR[1],500); _gy=np.linspace(YR[0],YR[1],500); _M=((_gx[None,:]>=0)|(_gy[:,None]>=0)); _rgba=np.zeros((500,500,4)); _rgba[...,:3]=to_rgb(BLUE); _rgba[...,3]=0.16*_M
axDen.imshow(_rgba,origin="lower",extent=(XR[0],XR[1],YR[0],YR[1]),aspect="auto",zorder=3,interpolation="nearest")
_oo=_scr.outlier.values.astype(bool); _jr=np.random.default_rng(3); axDen.scatter(xs_[_oo]+_jr.uniform(-0.03,0.03,int(_oo.sum())),ys_[_oo]+_jr.uniform(-0.03,0.03,int(_oo.sum())),s=5.5,color=ORG,alpha=0.85,lw=0,zorder=4,rasterized=True); from matplotlib.lines import Line2D; axDen.legend(handles=[Line2D([],[],marker="o",ls="",color=ORG,ms=4,label="Outlier repeats ({:,})".format(int(_oo.sum())))],loc="upper left",fontsize=8,frameon=True,framealpha=0.9,edgecolor="none",borderpad=0.3,handletextpad=0.2);  axDen.axvline(0,color="#555555",lw=0.8,ls="--",zorder=3); axDen.axhline(0,color="#555555",lw=0.8,ls="--",zorder=3)
axDen.text(0.97,0.03,"Variable repeats",transform=axDen.transAxes,ha="right",va="bottom",fontsize=8,color=BLUE,fontweight="bold",zorder=4)
axDen.set_xlim(*XR); axDen.set_ylim(*YR)
axDen.set_xticks([-2,-1,0,1,2]); axDen.set_xticklabels(["≤0.01","0.1","1","10","100"]); axDen.set_yticks([-2,-1,0,1,2]); axDen.set_yticklabels(["≤0.01","0.1","1","10","100"])
axDen.set_xlabel("IQR spread (repeat units)",fontsize=8,labelpad=3); axDen.set_ylabel("MAD spread (repeat units)",fontsize=8,labelpad=3); axDen.tick_params(labelsize=8,length=2.5)
axDen.set_title("{:,} screened repeats".format(len(_sd)),fontsize=8,loc="left",pad=4)
cx2=axDen.inset_axes([0.05,0.5,0.03,0.2]); cb2=fig.colorbar(im2,cax=cx2); _tk=[t for t in [1,10,100,1000] if t<=Hs2.max()]; cb2.set_ticks(_tk); cb2.set_ticklabels([str(t) for t in _tk]); cb2.ax.tick_params(labelsize=8,length=2); cb2.set_label("repeats per bin",fontsize=8,labelpad=2); cx2.yaxis.set_label_position("right")

CS="#E88E8E"; CV=BLUE; CO=ORG
from scipy.stats import fisher_exact
S=S.copy()
ix=np.where(vm)[0]; ok=np.ones(len(ix),bool)  # m is mfull[vm]: direct row indexing (coordinate keys are not unique in the BED)
print('variable matched in screened',ok.sum(),'of',len(m))
V=np.zeros(len(S),bool); V[ix[ok]]=True
O=np.zeros(len(S),bool); O[:]=np.asarray(yF,bool)
reg=S.GencodeGeneRegion.fillna('intergenic').replace({'CDS':'Exon','exon':'Exon','promoter':'Promoter',"5' UTR":"5′ UTR","3' UTR":"3′ UTR",'intron':'Intron','intergenic':'Intergenic'}).values
isl=(pd.to_numeric(S.cpgi_distance_bp,errors='coerce').fillna(1e9).values<=0)
prom=(reg=='Promoter')
print('island frac',isl.mean().round(3),'prom frac',prom.mean().round(3),'V',V.sum(),'O',O.sum())
ELEM=['Promoter',"5′ UTR",'Exon','Intron',"3′ UTR",'Intergenic']
feats={e:(reg==e) for e in ELEM}; feats['CpG island']=isl; feats['Promoter + island']=prom&isl
FN=list(feats)
mot=S.CanonicalMotif.fillna('').values
def fish(a,b,x):
    # a,b boolean group masks; x boolean feature
    A=(a&x).sum()+0.5;B=(a&~x).sum()+0.5;C=(b&x).sum()+0.5;D=(b&~x).sum()+0.5
    o=A*D/(B*C); se=np.sqrt(1/A+1/B+1/C+1/D)
    p=fisher_exact([[(a&x).sum(),(a&~x).sum()],[(b&x).sum(),(b&~x).sum()]])[1]
    return o,o*np.exp(-1.96*se),o*np.exp(1.96*se),p
def tab(a,b,names,masks):
    r=[]
    for n,x in zip(names,masks):
        o,l,h,p=fish(a,b,x); r.append((n,100*(a&x).sum()/a.sum(),100*(b&x).sum()/b.sum(),o,l,h,p))
    return pd.DataFrame(r,columns=['name','pa','pb','OR','lo','hi','p'])
def motifs(a,b,thr=1.0):
    c=pd.Series(mot[a]).value_counts()/a.sum()*100; c2=pd.Series(mot[b]).value_counts()/b.sum()*100
    c=c.sort_index().sort_values(ascending=False,kind='stable'); c2=c2.sort_index().sort_values(ascending=False,kind='stable')   # deterministic order for tied motifs
    keep=[k for k in set(c.index)|set(c2.index) if k and (c.get(k,0)>=thr or c2.get(k,0)>=thr)]
    keep=sorted(keep,key=lambda k:(-c.get(k,0),k))[:14]  # tie-break by motif name (set order varies with PYTHONHASHSEED)
    return keep,[mot==k for k in keep]
def bars(ax,df,ca,cb,cut=None,xmax=None):
    n=len(df); yy=np.arange(n)[::-1]
    tr=(lambda v:v)
    ax.barh(yy+0.19,tr(df.pa.values),0.36,color=ca,lw=0); ax.barh(yy-0.19,tr(df.pb.values),0.36,color=cb,lw=0)
    ax.set_yticks(yy); ax.set_yticklabels(df.name,fontsize=8); ax.tick_params(length=2,width=0.5)
    if cut is not None:
        mx=max(df.pa.max(),df.pb.max()); top=int(max(20,5*np.ceil(mx/5.0))); ax.set_xticks(list(range(0,top+1,5))); ax.set_xticklabels([str(t) for t in range(0,top+1,5)],fontsize=8); ax.set_xlim(0,top)
    ax.set_ylim(-0.9,n-0.4); ax.set_xlabel('% of repeats',fontsize=8)
def orp(ax,df,col):
    n=len(df); yy=np.arange(n)[::-1]
    ax.axvline(1,color='0.4',lw=0.6,ls='--')
    for i,r in df.iterrows():
        k=n-1-df.index.get_loc(i)
        ax.plot([r.lo,r.hi],[k,k],color=col,lw=1.0); ax.plot(r.OR,k,'o',ms=3.2,color=col,mec='none' if r.p>=0.05 else 'k',mew=0.5)
        if r.p<0.05: ax.text(r.hi*1.4,k,'*',va='center',fontsize=8)
    _fl=df.lo.replace([np.inf,-np.inf],np.nan).dropna(); _fh=df.hi.replace([np.inf,-np.inf],np.nan).dropna(); _lo=max(0.02,min(0.25,float(_fl.min())*0.8)) if len(_fl) else 0.25; _hi=max(4.0,float(_fh.max())*1.6) if len(_fh) else 4.0; _tk=[t for t in [0.25,1,4,16,64] if _lo<=t<=_hi]; ax.set_xscale('log'); ax.set_xlim(_lo,_hi); ax.set_xticks(_tk); ax.set_xticklabels([('%g'%t) for t in _tk],fontsize=8); ax.minorticks_off(); ax.set_yticks(yy); ax.set_yticklabels([]); ax.set_ylim(-0.9,n-0.4)
    ax.set_xlabel('OR (95% CI)',fontsize=8); ax.tick_params(length=2,width=0.5)
    for i_,r_ in df.iterrows():
        k_=n-1-df.index.get_loc(i_)
        ax.text(1.04,k_,"%.2f (%.2f-%.2f)"%(r_.OR,r_.lo,min(r_.hi,999)),transform=ax.get_yaxis_transform(),fontsize=7,va="center",ha="left")
def row(spec,specM,A,B,ca,cb,labA,labB,fig,order=None):
    sub=GridSpecFromSubplotSpec(1,2,subplot_spec=spec,width_ratios=[1.35,1.0],wspace=0.14); subM=GridSpecFromSubplotSpec(1,2,subplot_spec=specM,width_ratios=[1.35,1.0],wspace=0.14)
    d1=tab(A,B,FN,[feats[k] for k in FN]); kk,mm=(motifs(A,B) if order is None else (list(order),[mot==k_ for k_ in order])); d2=tab(A,B,kk,mm)
    e=fig.add_subplot(sub[0]); bars(e,d1,ca,cb); e.set_title('Genomic element / CpG island',fontsize=8)
    f=fig.add_subplot(sub[1]); orp(f,d1,ca)
    g=fig.add_subplot(subM[0]); bars(g,d2,ca,cb,cut=5); g.set_title('Repeat motif (≥1%)' if order is None else 'Repeat motif (same order as variable)',fontsize=8)
    h=fig.add_subplot(subM[1]); orp(h,d2,ca)
    return e,f,g,h,d1,d2

pass
_vo=V&~O; _ou=O&~V; _nn=~(V|O)
def tri(spec,names,masks,title,cut=None):
    sub=GridSpecFromSubplotSpec(1,3,subplot_spec=spec,width_ratios=[1.5,1.0,0.95],wspace=0.10)
    n=len(names); yy=np.arange(n)[::-1]; rows=[]
    for nm,x in zip(names,masks):
        ov,lv,hv,pv=fish(_vo,_nn,x); oo,lo_,ho,po=fish(_ou,_nn,x)
        rows.append((nm,100*(_vo&x).sum()/_vo.sum(),100*(_ou&x).sum()/_ou.sum(),100*(_nn&x).sum()/_nn.sum(),ov,lv,hv,pv,oo,lo_,ho,po))
    D=pd.DataFrame(rows,columns=["name","pct_variable_only","pct_outlier_only","pct_other_screened","OR_variable","lo_variable","hi_variable","p_variable","OR_outlier","lo_outlier","hi_outlier","p_outlier"])
    ax=fig.add_subplot(sub[0])
    ax.barh(yy+0.27,D.pct_variable_only.values,0.26,color=CV,lw=0); ax.barh(yy,D.pct_outlier_only.values,0.26,color=CO,lw=0); ax.barh(yy-0.27,D.pct_other_screened.values,0.26,color=CS,lw=0)
    ax.set_yticks(yy); ax.set_yticklabels(D.name,fontsize=8); ax.set_ylim(-0.9,n-0.4); ax.set_xlabel("% of repeats",fontsize=8); ax.tick_params(length=2,width=0.5,labelsize=8); ax.set_title(title,fontsize=8)
    ax.legend(handles=[plt.Rectangle((0,0),1,1,color=CV),plt.Rectangle((0,0),1,1,color=CO),plt.Rectangle((0,0),1,1,color=CS)],labels=["Variable only","Outlier only","Other screened"],fontsize=8,frameon=False,loc="lower right")
    ao=fig.add_subplot(sub[1]); ao.axvline(1,color="0.4",lw=0.6,ls="--")
    fin=np.concatenate([D[c].values for c in ["lo_variable","hi_variable","lo_outlier","hi_outlier"]]); fin=fin[np.isfinite(fin)]
    lo_x=max(0.02,min(0.25,float(fin.min())*0.8)); hi_x=max(4.0,float(fin.max())*1.6)
    for k,(i_,r_) in enumerate(D.iterrows()):
        y0=yy[k]
        ao.plot([r_.lo_variable,r_.hi_variable],[y0+0.14]*2,color=CV,lw=1.0); ao.plot(r_.OR_variable,y0+0.14,"o",ms=3.5,color=CV)
        ao.plot([r_.lo_outlier,r_.hi_outlier],[y0-0.14]*2,color=CO,lw=1.0); ao.plot(r_.OR_outlier,y0-0.14,"o",ms=3.5,color=CO)
    tk=[v for v in [0.25,1,4,16,64] if lo_x<=v<=hi_x]
    ao.set_xscale("log"); ao.set_xlim(lo_x,hi_x); ao.set_xticks(tk); ao.set_xticklabels([("%g"%v) for v in tk],fontsize=8); ao.minorticks_off()
    ao.set_yticks(yy); ao.set_yticklabels([]); ao.set_ylim(-0.9,n-0.4); ao.set_xlabel("OR vs other screened (95% CI)",fontsize=8); ao.tick_params(length=2,width=0.5)
    at=fig.add_subplot(sub[2]); at.axis("off"); at.set_xlim(0,1); at.set_ylim(-0.9,n-0.4)
    at.text(0.0,1.01,"variable-only",transform=at.transAxes,fontsize=7,color=CV,fontweight="bold",va="bottom"); at.text(0.52,1.01,"outlier-only",transform=at.transAxes,fontsize=7,color=CO,fontweight="bold",va="bottom")
    for k,(i_,r_) in enumerate(D.iterrows()):
        at.text(0.0,yy[k],"%.2f (%.2f-%.2f)"%(r_.OR_variable,r_.lo_variable,min(r_.hi_variable,999)),fontsize=7,color=CV,va="center",ha="left")
        at.text(0.52,yy[k],"%.2f (%.2f-%.2f)"%(r_.OR_outlier,r_.lo_outlier,min(r_.hi_outlier,999)),fontsize=7,color=CO,va="center",ha="left")
    return ax,ao,D
_cvm=pd.Series(mot[_vo]).value_counts()/_vo.sum()*100; _com=pd.Series(mot[_ou]).value_counts()/_ou.sum()*100
_mset=sorted(set(k for k in _cvm.index if k and _cvm[k]>=1.0)|set(k for k in _com.index if k and _com[k]>=1.0))
_mset=sorted(_mset,key=lambda k:(-max(_cvm.get(k,0),_com.get(k,0)),k))[:15]; _mset=sorted(_mset,key=lambda k:(-_cvm.get(k,0),k))
e2,f2,d1v=tri(gs[2],FN,[feats[k] for k in FN],"Genomic element / CpG island")
g2,h2,d2v=tri(gs[3],_mset,[mot==k for k in _mset],"Repeat motif (>=1% in variable-only or outlier-only; ordered by variable-only)")

pass
aI=fig.add_subplot(rowg[1]); uvK=u
_x=np.log10(np.clip(uvK.r_p90.values,1,None)); _y=np.log10(np.clip(uvK.gap_up.values,0.03,None))
XR2=[0,3.4]; YR2=[-1.5,4.0]
_H,_a2,_b2=np.histogram2d(_x,_y,bins=[90,90],range=[XR2,YR2]); _Hs=gaussian_filter(_H,1.2)
_im=aI.imshow(np.ma.masked_less(_Hs.T,0.3),origin="lower",extent=(XR2[0],XR2[1],YR2[0],YR2[1]),aspect="auto",cmap=cmap_,norm=LogNorm(vmin=0.3,vmax=_Hs.max()),interpolation="bilinear",zorder=2)
_gx2=np.linspace(XR2[0],XR2[1],500); _gy2=np.linspace(YR2[0],YR2[1],500); _M2=((_gx2[None,:]>=np.log10(5))|(_gy2[:,None]>=np.log10(5))); _rgba2=np.zeros((500,500,4)); _rgba2[...,:3]=to_rgb(ORG); _rgba2[...,3]=0.16*_M2
aI.imshow(_rgba2,origin="lower",extent=(XR2[0],XR2[1],YR2[0],YR2[1]),aspect="auto",zorder=3,interpolation="nearest")
aI.axvline(np.log10(5),color="#555555",lw=0.8,ls="--",zorder=4); aI.axhline(np.log10(5),color="#555555",lw=0.8,ls="--",zorder=4)
aI.text(0.97,0.03,"Outlier repeats",transform=aI.transAxes,ha="right",va="bottom",fontsize=8,color="#8A5A00",fontweight="bold",zorder=5)
aI.set_xlim(*XR2); aI.set_ylim(*YR2); aI.set_box_aspect(0.85); aI.set_anchor("N")
aI.set_xticks([0,1,2,3]); aI.set_xticklabels(["1","10","100","1000"]); aI.set_yticks([-1,0,1,2,3,4]); aI.set_yticklabels(["0.1","1","10","100","1000","10$^4$"])
aI.set_xlabel("Longest allele ÷ 90th percentile",fontsize=8,labelpad=3); aI.set_ylabel("Largest empty gap ÷ bulk spread",fontsize=8,labelpad=3); aI.tick_params(labelsize=8,length=2.5)
aI.set_title("{:,} screened repeats".format(len(uvK)),fontsize=8,loc="left",pad=4)
uv=u[vm]
_cx=aI.inset_axes([0.05,0.62,0.03,0.2]); _cb=fig.colorbar(_im,cax=_cx); _tk2=[t for t in [1,10,100,1000] if t<=_Hs.max()]; _cb.set_ticks(_tk2); _cb.set_ticklabels([str(t) for t in _tk2]); _cb.ax.tick_params(labelsize=8,length=2); _cb.set_label("repeats per bin",fontsize=8,labelpad=2); _cx.yaxis.set_label_position("right")
d1o,d2o=d1v,d2v


# ---- variable-filter examples (SD and outlier-allele criteria), same style as the outlier examples
rv=np.random.default_rng(11)
axBv=[]
for i,(ttl,bsd,nfar,wid) in enumerate([("Not variable",0.35,0,0.4),("IQR or MAD spread ≥ 1 unit",1.4,0,0.5)]):
    ax=fig.add_subplot(cgv[i]); axBv.append(ax)
    xs=rv.normal(10,bsd,70); xs=np.clip(xs,2,19); ax.scatter(xs,rv.uniform(-0.3,0.3,70),s=12,color=GRY,lw=0)
    if nfar: ax.scatter(rv.uniform(14,19,nfar),np.zeros(nfar),s=16,color="#0072B2",lw=0)
    ax.axhline(-0.55,color="k",lw=0.6); ax.set_xlim(0,22); ax.set_ylim(-0.8,1.0); ax.axis("off")
    ax.set_title(ttl,fontsize=8,loc="left",pad=2)
    if i==1: ax.annotate("",xy=(10+bsd,0.6),xytext=(10-bsd,0.6),arrowprops=dict(arrowstyle="<->",lw=0.8,color=BLUE)); ax.text(10,0.72,"spread",ha="center",fontsize=8,color=BLUE)
    if i==2: ax.text(16.5,0.35,"tail alleles",ha="center",fontsize=8,color="#0072B2")
# real examples
flc=fl[["bed_idx","sd","nout","variable","chrom","s"]].copy()
gene_by=dict(zip(zip(S.chrom,S.s),S.gene.fillna('').values)); mot_by=dict(zip(zip(S.chrom,S.s),S.CanonicalMotif.fillna('').values))
cand_stable=flc[(~flc.variable.astype(bool))]
cand_sd=flc[(flc.sd>=1.2)&(flc.sd<=2.0)&(flc.nout<=10)]
cand_out=flc[(flc.sd<0.8)&(flc.nout>=150)&(flc.nout<=600)]
print('example pools',len(cand_stable),len(cand_sd),len(cand_out))
def pick(c,seed):
    if len(c)==0: return None
    return int(c.sample(1,random_state=seed).bed_idx.iloc[0])
def modefrac(j):
    al_=np.concatenate([np.asarray(Lg[j],float),np.asarray(Sh[j],float)]); al_=np.round(al_[np.isfinite(al_)]).astype(int)
    return np.bincount(al_-al_.min()).max()/len(al_)
j_stable=int(cand_stable[cand_stable.bed_idx.map(lambda j:modefrac(j)>0.99)].sort_values('sd').bed_idx.iloc[0])
print('stable example',j_stable,round(modefrac(j_stable),3))
js=[j_stable,pick(cand_sd,4)]
axCv=[]
for i,(j,ttl) in enumerate(zip(js,["Not variable","IQR or MAD spread ≥ 1 unit"])):
    ax=fig.add_subplot(dgv[i]); axCv.append(ax)
    if j is None: ax.axis("off"); continue
    al=np.concatenate([np.asarray(Lg[j],float),np.asarray(Sh[j],float)]); al=al[np.isfinite(al)]
    r_=flc[flc.bed_idx==j].iloc[0]; k_=(r_.chrom,r_.s)
    bn=np.arange(np.floor(al.min())-0.5,np.ceil(al.max())+1.5,1.0)
    ax.hist(al,bins=bn,color="#B3B3B3",lw=0); ax.set_yscale("log"); ax.set_ylim(0.7,3e4); (ax.set_xlim(0,20) if i==0 else None)
    gnm=gene_by.get(k_,""); gnm="" if str(gnm).startswith("ENSG") else gnm; ax.set_title(("$\\mathit{%s}$, %s repeat"%(gnm,mot_by.get(k_,""))) if gnm else "%s:%d, %s repeat"%(r_.chrom,r_.s,mot_by.get(k_,"")),fontsize=8,loc="left",pad=2)
    ax.text(0.97,0.93,"spread %.1f; %d tail allele%s"%(r_.sd,r_.nout,"" if int(r_.nout)==1 else "s"),transform=ax.transAxes,ha="right",va="top",fontsize=8)
    ax.set_xlabel("length (repeat units)",fontsize=8); ax.tick_params(labelsize=8,length=2.5)
    if i==0: ax.set_ylabel("alleles (log scale)",fontsize=8)
print('examples',js)


_vo=V&~O; _ou=O&~V; _nn=~(V|O)
print("volcano groups variable-only",int(_vo.sum()),"outlier-only",int(_ou.sum()),"screened in neither",int(_nn.sum()))
def _bh(p):
    p=np.asarray(p,float); m_=len(p); o_=np.argsort(p); q=np.empty(m_); q[o_]=np.minimum.accumulate((p[o_]*m_/np.arange(1,m_+1))[::-1])[::-1]; return np.minimum(q,1)
def _vtab2(names,masks):
    rows=[]
    for n,x in zip(names,masks):
        if int(((_vo|_ou)&x).sum())<1: continue
        row={"name":n}
        for g,tag in [(_vo,"v"),(_ou,"o")]:
            A=int((g&x).sum()); B=int((g&~x).sum()); C=int((_nn&x).sum()); D=int((_nn&~x).sum())
            row["l2"+tag]=np.log2((A+0.5)*(D+0.5)/((B+0.5)*(C+0.5))); row["p"+tag]=fisher_exact([[A,B],[C,D]])[1]; row["n"+tag]=A
        rows.append(row)
    d=pd.DataFrame(rows).set_index("name")
    for tag in "vo":
        d["q"+tag]=_bh(d["p"+tag].values); d["y"+tag]=-np.log10(d["p"+tag].clip(lower=1e-300))
    return d
def _volc2(ax,d,title,nlab):
    # one dot per feature: x = log2 OR of variable-only vs other screened, y = log2 OR of outlier-only vs other screened
    sig=((d.qv<0.05)|(d.qo<0.05)).values
    both=((d.qv<0.05)&(d.qo<0.05)).values
    ax.axhline(0,color="#888888",lw=0.6,ls="--",zorder=1); ax.axvline(0,color="#888888",lw=0.6,ls="--",zorder=1)
    ax.scatter(d.l2v[~sig],d.l2o[~sig],s=10,c="#C8C8C8",linewidths=0,zorder=2)
    ax.scatter(d.l2v[sig],d.l2o[sig],s=22,c="#222222",linewidths=0,zorder=3)
    lim=max(abs(d.l2v).max(),abs(d.l2o).max())*1.25; ax.set_xlim(-lim,lim); ax.set_ylim(-lim,lim)
    d=d.assign(pm=d[["pv","po"]].min(axis=1),qm=d[["qv","qo"]].min(axis=1)); top=d[d.qm<0.05].sort_values("pm").head(nlab); _pl=[]
    for nm,rw in top.iterrows():
        x_,y_=rw.l2v,rw.l2o
        k=sum(1 for (px,py) in _pl if abs(x_-px)<lim*0.45 and abs(y_-py)<lim*0.16); _pl.append((x_,y_))
        ax.annotate(nm,(x_,y_),xytext=(3 if x_>=0 else -3,2+9*k),textcoords="offset points",ha="left" if x_>=0 else "right",va="bottom",fontsize=7)
    ax.set_xlabel("log2 OR, variable-only vs other screened",fontsize=8,color=BLUE); ax.set_ylabel("log2 OR, outlier-only vs other screened",fontsize=8,color=ORG)
    ax.set_title(title,fontsize=8,loc="left",pad=6); ax.tick_params(labelsize=8,length=2.5)
    for s_ in ["top","right"]: ax.spines[s_].set_visible(False)
    ax.text(0.98,0.98,"enriched in both",transform=ax.transAxes,ha="right",va="top",fontsize=7,color="#555555")
    ax.text(0.02,0.02,"depleted in both",transform=ax.transAxes,ha="left",va="bottom",fontsize=7,color="#555555")
    ax.text(0.98,0.02,"variable only",transform=ax.transAxes,ha="right",va="bottom",fontsize=7,color=BLUE)
    ax.text(0.02,0.98,"outlier only",transform=ax.transAxes,ha="left",va="top",fontsize=7,color=ORG)
    ax.text(-0.22,1.08,("H" if title.startswith("Genomic") else "I"),transform=ax.transAxes,fontsize=10,fontweight="bold",va="bottom")

_dE=_vtab2(FN,[feats[n] for n in FN])
_mcnt=pd.Series(mot[_vo|_ou]).value_counts(); _mn=[m1 for m1 in _mcnt.index if m1]
_dM=_vtab2(_mn,[mot==m1 for m1 in _mn])
ax1=fig.add_subplot(rowg[2]); _volc2(ax1,_dE,"Genomic element / CpG island",8); ax1.set_box_aspect(1.0)
ax2=fig.add_subplot(rowg[3]); _volc2(ax2,_dM,"Repeat motif",7); ax2.set_box_aspect(1.0)
ax1.text(-0.30,1.40,"H",transform=ax1.transAxes,fontsize=10,fontweight="bold"); ax2.text(-0.30,1.40,"I",transform=ax2.transAxes,fontsize=10,fontweight="bold")
print("volcano elements",len(_dE),"motifs",len(_dM),"sig var",int((_dE.qv<0.05).sum()),int((_dM.qv<0.05).sum()),"sig out",int((_dE.qo<0.05).sum()),int((_dM.qo<0.05).sum()))
_dE.to_csv(os.path.expanduser("~/fig1_run/out/volcano_elements.csv")); _dM.to_csv(os.path.expanduser("~/fig1_run/out/volcano_motifs.csv"))
axDen.set_anchor('N')
fig.canvas.draw()
from matplotlib.patches import Rectangle
_rend=fig.canvas.get_renderer()
def _group_box(rows,letter_ax,label,colr):
    cells=[blk[r,1].get_position(fig) for r in rows]
    y0=min(c.y0 for c in cells); y1=max(c.y1 for c in cells); x0=min(c.x0 for c in cells)
    axs=[a for a in fig.axes if a.get_position().x0>=x0-1e-3 and y0-0.01<=(a.get_position().y0+a.get_position().y1)/2<=y1+0.01]
    tb=[a.get_tightbbox(_rend).transformed(fig.transFigure.inverted()) for a in axs]
    xx0=letter_ax.get_position().x0-0.045-0.006; xx1=max(t.x1 for t in tb)+0.004; yy0=min(t.y0 for t in tb)-0.004; yy1=max(t.y1 for t in tb)+0.004
    fig.add_artist(Rectangle((xx0,yy0),xx1-xx0,yy1-yy0,transform=fig.transFigure,fill=False,ec=colr,lw=1.0,zorder=0))
    fig.text(xx1-0.008,yy1,label,fontsize=8,fontweight="bold",color=colr,ha="right",va="center",bbox=dict(fc="white",ec="none",pad=1.5))
_group_box([0,1],axBv[0],"Variable repeats",BLUE); _group_box([2,3],axCs[0],"Outlier repeats",ORG)
for L_,ax_ in [("A",axA),("B",axBv[0]),("C",axCv[0]),("D",axCs[0]),("E",axD0),("F",axDen),("G",aI),("J",e2),("K",f2),("L",g2),("M",h2)]:
    bb=ax_.get_position(); off=(0.058 if L_ in "JL" else (0.045 if L_ in "BCDEFGHI" else (0.012 if L_ in "A" else 0.030)))
    fig.text(bb.x0-off,bb.y1+0.010,L_,fontsize=10,fontweight="bold",ha="left",va="bottom")
d1v.to_csv(C+"fig1/fig1_E_F_variable_vs_screened.csv",index=False); d2v.to_csv(C+"fig1/fig1_G_H_variable_vs_screened.csv",index=False); d1o.to_csv(C+"fig1/fig1_J_K_outlier_vs_variable.csv",index=False); d2o.to_csv(C+"fig1/fig1_L_M_outlier_vs_variable.csv",index=False)


axDen.set_box_aspect(0.85)
# tables from this run
pd.DataFrame([("TRExplorer v2.0 catalog",5599658),("GC-rich repeats",139660),("Screened repeats",len(u)),("Variable repeats",N_VAR),("Outlier repeats",int(y.sum()))],columns=["set","n"]).to_csv(C+"tables/TableS1_locus_funnel.csv",index=False)
pd.DataFrame({k:res2[k] for k in ["Screened repeats","Variable repeats","Outlier repeats"]}).fillna(0).astype(int).to_csv(C+"tables/TableS2_locus_class_by_intersection.csv")
PAL.save(fig,FIG+"fig1_sketch_draft_draft_final.png",dpi=300,bbox_inches="tight"); print("saved fig1 main")
