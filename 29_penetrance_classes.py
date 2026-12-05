# 21 (dose + permutation + tiers; builds on 19): first-pass per-locus test of expanded (outlier) alleles on flank methylation.
# Primary: allele-level WLS (homozygotes included), outlier vs non-outlier haplotypes within locus, covariates age, sex, ancestry group; person-cluster robust SE, t with df = outlier-carrier persons - 1.
# Secondary: heterozygous carriers (one outlier, one non-outlier haplotype): within-person difference. Replication: persons split in halves (seed 11); per-locus, no pooling.
import os,sys,time; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT,THRESH
import numpy as np,pandas as pd; from scipy import stats
KMIN=int(os.environ.get("KMIN","5")); H=os.path.expanduser("~"); P=IN+"trgt_parsed/"; A=H+"/cohort_v2/arrays/"; AR=H+"/cohort_v2/arrays_roi/"; HL=H+"/cohort_v2/arrays_hp_len/"; GAP=3; MINR=3; MINC=5; t0=time.time()
pers=[int(l.strip()) for l in open(H+"/trgt_parsed/persons.txt")]; spers=[l.strip() for l in open(A+"persons.txt")]; si={p:i for i,p in enumerate(spers)}; sel=np.array([si[str(p)] for p in pers]); npers=len(pers)
cov=pd.read_csv(OUT+"fig1/person_covariates.csv"); assert list(cov.person)==pers
age=cov.age.values.astype(float); age=(age-np.nanmean(age))/np.nanstd(age); male=cov.male.values.astype(float); D=pd.get_dummies(cov.anc.astype(str),drop_first=True).values.astype(float); Xp=np.column_stack([age,male,D]); okp=np.isfinite(Xp).all(1)
half=np.random.default_rng(11).random(npers)<0.5
ld=lambda f: np.load(f,mmap_mode="r")[sel]
l1=ld(HL+"l1.npy"); l2=ld(HL+"l2.npy"); n1=ld(A+"n1.npy"); n2=ld(A+"n2.npy"); m1=ld(AR+"fm1.npy"); m2=ld(AR+"fm2.npy"); c1=ld(AR+"fc1.npy"); c2=ld(AR+"fc2.npy"); print("loaded",round(time.time()-t0),flush=True)
Lg=np.load(P+"long_len_loci_major.npy",mmap_mode="r"); Sh=np.load(P+"short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]; mot=[b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0] for b in bed]; mlen=np.array([len(m) for m in mot])
el=pd.read_csv(OUT+"fig1/outlier_methylation_eligibility.csv"); el=el[el.k_meth>=KMIN]; print("eligible loci",len(el),flush=True)
def fit(y,out,w,pp,Xc):
    X=np.column_stack([np.ones(len(y)),out,Xc]); X=X[:,np.r_[True,True,X[:,2:].std(0)>0]]; K=X.shape[1]
    if out.std()==0 or len(y)<=K+2: return np.nan,np.nan,0
    XtWX=X.T@(X*w[:,None]); br=np.linalg.pinv(XtWX); beta=br@(X.T@(w*y)); e=y-X@beta; sc=X*(w*e)[:,None]
    u,inv=np.unique(pp,return_inverse=True); G=len(u); Sg=np.zeros((G,K)); np.add.at(Sg,inv,sc); V=br@(Sg.T@Sg)@br*G/(G-1)*(len(y)-1)/(len(y)-K)
    return beta[1],np.sqrt(V[1,1]),G

from statsmodels.stats.multitest import multipletests
FLOOR=float(os.environ.get("FLOOR","0.01")); BMAX=10000; HETFRAC=float(os.environ.get('HETFRAC','0.25')); rngp=np.random.default_rng(21)
def fit2(y,E,w,pp,Xc):
    X=np.column_stack([np.ones(len(y)),E,Xc]); X=X[:,np.r_[True,True,True,X[:,3:].std(0)>0]]; K=X.shape[1]
    XtWX=X.T@(X*w[:,None]); br=np.linalg.pinv(XtWX); beta=br@(X.T@(w*y)); e=y-X@beta; sc=X*(w*e)[:,None]
    u,inv=np.unique(pp,return_inverse=True); G=len(u); Sg=np.zeros((G,K)); np.add.at(Sg,inv,sc); V=br@(Sg.T@Sg)@br*G/(G-1)*(len(y)-1)/(len(y)-K)
    return beta[1:3],V[1:3,1:3]
def perm_p(w,yr,out2,dose2):
    sw=w.sum(); r=yr-(w@yr)/sw
    def stat(e1,e2):
        m1=w@e1/sw; m2=w@e2/sw; c1=e1-m1; c2=e2-m2; S11=w@(c1*c1); S12=w@(c1*c2); S22=w@(c2*c2); t1=w@(c1*r); t2=w@(c2*r); det=S11*S22-S12**2
        if S11<=1e-12: return 0.0
        if det<=1e-9*S11*max(S22,1e-12): return t1*t1/S11
        return ((S22*t1-S12*t2)*t1+(S11*t2-S12*t1)*t2)/det
    s0=stat(out2.ravel(),dose2.ravel()); n=out2.shape[0]; ex=0; b=0
    while b<BMAX:
        idx=rngp.permutation(n); b+=1
        if stat(out2[idx].ravel(),dose2[idx].ravel())>=s0-1e-15: ex+=1
        if ex>=25 and b>=100: break
    return (ex+1)/(b+1),b

# ---- 23: composed outlier-methylation figure in the style of the ancestry figure (14g). Calls from outlier_methylation_test_v2.csv.
import glob,shutil,datetime
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.gridspec import GridSpec
import matplotlib.ticker as mt
from figlib import *
PUR="#CC79A7"; GRYD="#8C8C8C"; GRYL="#CFCFCF"
R=pd.read_csv(OUT+"fig1/outlier_methylation_test_v2.csv")
ff=glob.glob(OUT+"**/locus_features_by_idx.csv",recursive=True)[0]; F=pd.read_csv(ff).set_index("idx")
R=R.join(F[["island_x","promoter_x","msize"]],on="idx")
R["isl"]=R.island_x.fillna(False).astype(bool); R["pro"]=R.promoter_x.fillna(False).astype(bool); R["both"]=R.isl&R.pro
R["msz"]=R.msize.clip(upper=8).astype(int)
sigf=(R.q_joint<0.05)&(R.eff_med.abs()>=0.01)
R["st"]=np.where(R.hit,"hit",np.where(R.class_effect,"class",np.where(sigf,"nohet","ns")))
nq=int((R.q_joint<0.05).sum()); N=[4435,1111,nq,int(sigf.sum()),int(R.hit.sum())]; print("steps",N,"class",int(R.class_effect.sum()))
def arrays(j):
    row=el[el.idx==j].iloc[0]; rr,gr=row.ratio_rule,row.gap_rule
    Lb=np.asarray(Lg[j],float); Sb=np.asarray(Sh[j],float); allb=np.concatenate([Lb,Sb]); allb=allb[np.isfinite(allb)&(allb>0)]
    p90=np.percentile(allb,90); med=np.median(allb); u=np.unique(allb[allb>med]); thr=np.inf
    if rr: thr=min(thr,THRESH*p90)
    if gr and len(u)>=2: v=np.concatenate([[med],u]); i=int(np.diff(v).argmax()); thr=min(thr,u[i])
    T=thr/mlen[j]-1e-9; L=Lb/mlen[j]; S=Sb/mlen[j]; a=np.asarray(l1[:,j],float); b=np.asarray(l2[:,j],float); r1=np.asarray(n1[:,j]); r2=np.asarray(n2[:,j])
    cA=np.asarray(c1[:,j],float); cB=np.asarray(c2[:,j],float); mA=np.asarray(m1[:,j],float); mB=np.asarray(m2[:,j],float)
    okb=(r1>=MINR)&(r2>=MINR)&~np.isnan(a)&~np.isnan(b)&~np.isnan(L)&~np.isnan(S)&(cA>=MINC)&(cB>=MINC)&okp
    gap=L-S; hom=okb&(gap<=0); conf=okb&(gap>GAP); longA=a>b
    mlong=np.where(longA,mA,mB); clong=np.where(longA,cA,cB); mshort=np.where(longA,mB,mA); cshort=np.where(longA,cB,cA)
    ln=np.concatenate([L[hom],L[hom],L[conf],S[conf]]); mc=np.concatenate([mA[hom],mB[hom],mlong[conf],mshort[conf]]); cc=np.concatenate([cA[hom],cB[hom],clong[conf],cshort[conf]])
    g=(cc>0)&np.isfinite(mc)&np.isfinite(ln); ln,mc,cc=ln[g],mc[g],cc[g]; fr=mc/cc
    oL=L[conf]>T; oS=S[conf]>T; car=oL&~oS
    sx=np.column_stack([S[conf][car],L[conf][car]]); sy=np.column_stack([(mshort[conf]/np.maximum(cshort[conf],1))[car],(mlong[conf]/np.maximum(clong[conf],1))[car]])
    return ln,fr,(ln>T),T,sx,sy

def idx_of(ch,ps): return int(R[(R.chrom==ch)&(R.pos==ps)].idx.iloc[0])

# 29: reclassified by the distribution of methylation among outlier alleles in hit loci. Incomplete penetrance = two populations among outlier alleles (unchanged vs gained); uniform shift = unimodal. Graded = Figure 2 replicated loci.
plt.rcParams["font.size"]=7
from sklearn.mixture import GaussianMixture
import warnings; warnings.filterwarnings("ignore")
mcat=pd.read_pickle(IN+"merged_catalog2.pkl"); Fa=pd.read_csv(ff); assert len(mcat)==len(Fa)
Fa["reg"]=mcat.GencodeGeneRegion.values; rg=Fa.reg.fillna("intergenic").values; isl_=Fa.isl.astype(bool).values; tss_=Fa.tss.astype(bool).values; utr_=Fa.utr.astype(bool).values
Fa["cls"]=np.where(isl_&tss_,"Promoter + island",np.where(tss_,"Promoter only",np.where(isl_,"Island only",np.where(utr_|(rg=="5' UTR")|(rg=="promoter"),"5′ UTR only",np.where(np.isin(rg,["exon","CDS","3' UTR"]),"Exonic",np.where(rg=="intron","Intronic","Intergenic"))))))
Fa=Fa.set_index("idx")
M=pd.read_csv(OUT+"fig1/allele_anc_meta_v2_l2.csv"); M["rep"]=(M.q0<0.05)&(M.eff_m.abs()>=0.01)&M.agree.astype(bool)
rows=[]
for j in R[R.hit].idx:
    ln,fr,fo,Tj,sx,sy=arrays(int(j)); fo=np.asarray(fo,bool); x=fr[fo]; b=fr[~fo]; bm=np.median(b); bs=np.std(b)
    if len(x)<8: rows.append((int(j),len(x),np.nan,np.nan,np.nan,np.nan));continue
    g=GaussianMixture(2,random_state=0,n_init=3).fit(x.reshape(-1,1)); m=g.means_.ravel(); s=np.sqrt(g.covariances_.ravel()); w=g.weights_; o=np.argsort(m); hi=o[1]
    D=abs(m[1]-m[0])/np.sqrt((s[0]**2+s[1]**2)/2); frac=float(np.mean(x>bm+max(0.2,3*bs)))
    rows.append((int(j),len(x),D,w[hi],m[hi]-bm,frac))
P=pd.DataFrame(rows,columns=["idx","k_out","ashD","w_high","gain_high","frac_gained"])
P["cls_pen"]=np.where(P.ashD.isna(),"unclassified",np.where((P.ashD>=2)&P.w_high.between(.1,.9)&(P.gain_high>=0.2),"incomplete penetrance","uniform shift"))
IP=sorted(P[P.cls_pen=="incomplete penetrance"].idx); U=sorted(P[P.cls_pen=="uniform shift"].idx); NC=int((P.cls_pen=="unclassified").sum())
G=sorted(set(M[M.rep].idx))
CG="#0072B2"; CI="#CC79A7"; CU="#56B4E9"; GRYL=chr(35)+"CFCFCF"
groups=[("All genotyped loci",list(Fa.index),chr(35)+"BBBBBB"),("Graded (Fig. 2)",G,CG),("Uniform shift hits",U,CU),("Incomplete-penetrance hits",IP,CI)]
order=["Promoter + island","Promoter only","Island only","5′ UTR only","Exonic","Intronic","Intergenic"]
bins=[0,2,3,4,5,7,13,10**6]; bl=["1–2","3","4","5","6–7","8–13","≥14"]
def clean(ax):
    for s in ("top","right"): ax.spines[s].set_visible(False)
    ax.tick_params(length=2.5,width=0.6,labelsize=7)
    for s in ax.spines.values(): s.set_linewidth(0.6)
fig=plt.figure(figsize=(7.6,11.0))
gs=fig.add_gridspec(4,1,height_ratios=[0.95,1.05,1.4,0.75],hspace=0.62,left=0.14,right=0.97,top=0.965,bottom=0.045)
rng=np.random.default_rng(5)
subA=gs[0].subgridspec(1,3,wspace=0.3); cax=[]
carts=[("Incomplete penetrance: some outlier\nalleles gain methylation, some do not",CI),("Uniform shift: all outlier alleles\nare moderately more methylated",CU),("Graded: methylation rises with\nlength across all alleles",CG)]
for e,(ttl,col) in enumerate(carts):
    a=fig.add_subplot(subA[0,e]); cax.append(a)
    if e<2:
        xs=rng.uniform(0.0,0.9,40); a.scatter(xs,0.22+rng.normal(0,0.04,40),s=4,color=GRYL,lw=0); xo=rng.uniform(1.25,2.0,18)
        yo=np.where(rng.random(18)<0.45,0.82,0.22)+rng.normal(0,0.04,18) if e==0 else 0.5+rng.normal(0,0.04,18)
        a.scatter(xo,yo,s=6,color=col,lw=0); a.axvline(1.1,color="#555555",lw=0.6,ls="--")
    else:
        xs=rng.uniform(0.0,2.0,70); a.scatter(xs,0.2+0.28*xs+rng.normal(0,0.05,70),s=5,color=col,lw=0)
    a.set_xlim(-0.05,2.1); a.set_ylim(0,1); a.set_xticks([]); a.set_yticks([]); a.set_xlabel("Allele length →"); a.set_ylabel("Flank methylation" if e==0 else ""); a.set_title(ttl,fontsize=7,loc="left"); clean(a)
subB=gs[1].subgridspec(1,3,wspace=0.3); eax=[]
EXL=[(6315,"FRA10AC1 CCG",CI,"hit"),(10896,"chr20:37,411,709 AAGGG",CU,"hit"),(4903,None,CG,"graded")]
for e,(j,nm,col,kind) in enumerate(EXL):
    ln,fr,fo,Tj,sx,sy=arrays(j); fo=np.asarray(fo,bool); a=fig.add_subplot(subB[0,e]); eax.append(a)
    if nm is None: nm="%s %s"%(R[R.idx==j].chrom.iloc[0]+":"+"{:,}".format(int(R[R.idx==j].pos.iloc[0])),(lambda m_:(m_ if len(m_)<=12 else m_[:11]+"… ("+str(len(m_))+" bp)"))(R[R.idx==j].motif.iloc[0]))
    if kind=="graded":
        idn=np.arange(len(ln)); idn=rng.choice(idn,6000,replace=False) if len(idn)>6000 else idn
        a.scatter(ln[idn],fr[idn],s=2.5,color=col,alpha=0.35,lw=0,rasterized=True)
        lq=np.quantile(ln,np.linspace(0,1,9)); mx=[];my=[]
        for lo,hi in zip(lq[:-1],lq[1:]):
            mk=(ln>=lo)&(ln<=hi)
            if mk.sum()>20: mx.append(np.median(ln[mk])); my.append(np.median(fr[mk]))
        a.plot(mx,my,color="k",lw=1.0); ttl2="%s\n%s alleles"%(nm,"{:,}".format(len(ln)))
    else:
        idn=np.where(~fo)[0]; idn=rng.choice(idn,6000,replace=False) if len(idn)>6000 else idn
        a.scatter(ln[idn],fr[idn],s=2.5,color=GRYL,alpha=0.5,lw=0,rasterized=True); a.scatter(ln[fo],fr[fo],s=5,color=col,alpha=0.7,lw=0,rasterized=True); a.axvline(Tj,color="#555555",lw=0.6,ls="--")
        ttl2="%s\n%s of %s alleles outlier"%(nm,"{:,}".format(int(fo.sum())),"{:,}".format(len(fo)))
    a.set_xscale("log"); a.set_xlabel("Allele length (repeat units)"); a.set_ylabel("Flank methylation" if e==0 else ""); a.set_title(ttl2,fontsize=7,loc="left"); clean(a)
subC=gs[2].subgridspec(1,2,wspace=0.55)
axB=fig.add_subplot(subC[0,0]); yy=np.arange(len(order))[::-1]; w=0.2
for gi,(nm,ids,col) in enumerate(groups):
    cc=Fa.loc[ids].cls.value_counts(); n=len(ids)
    for y,c in zip(yy,order): axB.barh(y+(1.5-gi)*w,100*cc.get(c,0)/n,height=w*0.92,color=col)
axB.set_yticks(yy); axB.set_yticklabels(order,fontsize=6.5); axB.set_xlabel("% of loci in group"); clean(axB)
axC=fig.add_subplot(subC[0,1])
for gi,(nm,ids,col) in enumerate(groups):
    mb=pd.cut(Fa.loc[ids].msize,bins,labels=bl).value_counts(); n=len(ids)
    axC.bar(np.arange(len(bl))+(gi-1.5)*w,[100*mb.get(b,0)/n for b in bl],width=w*0.92,color=col)
axC.set_xticks(range(len(bl))); axC.set_xticklabels(bl); axC.set_xlabel("Repeat unit size (bp)"); axC.set_ylabel("% of loci in group"); clean(axC)
axC.legend(handles=[Patch(color=g[2],label="%s (%s)"%(g[0],"{:,}".format(len(g[1])))) for g in groups],frameon=False,loc="upper right",fontsize=6.5,handlelength=1,labelspacing=0.25)
# E fraction of outlier alleles gaining methylation
axE=fig.add_subplot(gs[3]); big=P[P.k_out>20]
for xi,(nm,col,ids) in enumerate((("Uniform shift",CU,U),("Incomplete penetrance",CI,IP))):
    v=big[big.idx.isin(ids)].frac_gained.values; axE.scatter(xi+rng.uniform(-0.2,0.2,len(v)),v,s=10,color=col,lw=0)
    if len(v): axE.hlines(np.median(v),xi-0.3,xi+0.3,color="k",lw=1.0)
axE.set_xlim(-0.6,1.6); axE.set_xticks([0,1]); axE.set_xticklabels(["Uniform shift","Incomplete penetrance"]); axE.set_ylabel("Fraction of outlier alleles\nthat gained methylation"); axE.set_ylim(-0.03,1.03); clean(axE)
axE.set_title("Hit loci with >20 outlier alleles (n = %d and %d)"%(int(big.idx.isin(U).sum()),int(big.idx.isin(IP).sum())),fontsize=7,loc="left")
fig.canvas.draw(); _r=fig.canvas.get_renderer(); _inv=fig.transFigure.inverted()
rows_=[[("A",cax[0])],[("B",eax[0])],[("C",axB),("D",axC)],[("E",axE)]]
for rw in rows_:
    yy_=max(_inv.transform((0,_a.get_tightbbox(_r).y1))[1] for _,_a in rw)
    for _l,_a in rw:
        _x0=_inv.transform((_a.get_tightbbox(_r).x0,0))[0]; fig.text(max(_x0-0.004,0.003),yy_+0.004,_l,fontsize=10,fontweight="bold",ha="left",va="bottom")
FG=OUT+"figs/"; PAL.save(fig,FG+"figS_penetrance_classes.png",dpi=300)
P.to_csv(OUT+"fig1/hit_penetrance_classes.csv",index=False)
print("IP",len(IP),"U",len(U),"unclassified(k<8)",NC,"graded",len(G),"IP&graded",len(set(IP)&set(G)),"U&graded",len(set(U)&set(G)))
print("IP class counts",Fa.loc[IP].cls.value_counts().to_dict()); print("U class counts",Fa.loc[U].cls.value_counts().to_dict())
