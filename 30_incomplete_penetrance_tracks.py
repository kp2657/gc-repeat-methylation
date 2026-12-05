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

# 30: genomic tracks for the incomplete-penetrance hit loci (class from script 29). Annotation: UCSC cpgIslandExt and ncbiRefSeqCurated (hg38).
plt.rcParams["font.size"]=7
from matplotlib.patches import Rectangle, Patch
mcat=pd.read_pickle(IN+"merged_catalog2.pkl"); fidx=pd.read_csv(ff).idx.values
RS=pd.Series(mcat.ReferenceRegionSize.values,index=fidx); GN=pd.Series(mcat.GencodeGeneName.values,index=fidx)
cp=pd.read_csv(IN+"cpgIslandExt.txt.gz",sep=chr(9),header=None); rf=pd.read_csv(IN+"ncbiRefSeqCurated.txt.gz",sep=chr(9),header=None)
cp=cp[[1,2,3]]; cp.columns=["c","s","e"]; rf=rf[[2,3,4,5,6,7,9,10,12]]; rf.columns=["c","st","ts","te","cs","ce","exs","exe","g"]
P=pd.read_csv(OUT+"fig1/hit_penetrance_classes.csv"); Q=P[P.cls_pen=="incomplete penetrance"].merge(R[["idx","chrom","pos","motif","msize","eff_med"]],on="idx").sort_values("eff_med",ascending=False).reset_index(drop=True)
CI="#CC79A7"; CG="#0072B2"; GR="#555555"; W=3000
def clean(ax):
    for s in ("top","right"): ax.spines[s].set_visible(False)
    ax.tick_params(length=2.5,width=0.6,labelsize=7)
    for s in ax.spines.values(): s.set_linewidth(0.6)
fig=plt.figure(figsize=(7.6,10.6)); n=len(Q)
gs=fig.add_gridspec(n+1,2,width_ratios=[1.15,1],height_ratios=[0.3]+[1]*n,hspace=0.35,wspace=0.03,left=0.12,right=0.985,top=0.965,bottom=0.075)
cols=[("Gene",0.0),("Motif",0.30),("TSS / island",0.50),("Outlier\nalleles",0.74),("Gained*",0.87)]
axh=fig.add_subplot(gs[0,1]); axh.axis("off"); axh.set_xlim(0,1); axh.set_ylim(0,1)
for t,x in cols: axh.text(x,0.05,t,fontsize=7,fontweight="bold",va="bottom",ha="left")
axt=fig.add_subplot(gs[0,0]); axt.axis("off")
last=None; allax=[]
for i,r in Q.iterrows():
    j=int(r.idx); ch=r.chrom; rs=int(r.pos); re=rs+int(RS.get(j,r.msize)); mid=(rs+re)/2
    ax=fig.add_subplot(gs[i+1,0]); allax.append(ax)
    g=rf[(rf.c==ch)&(rf.ts<mid+W)&(rf.te>mid-W)].copy()
    g["tss"]=np.where(g.st=="+",g.ts,g.te); g["d"]=(g.tss-mid).abs(); g=g.sort_values("d").drop_duplicates("g").head(3)
    for li,(_,t) in enumerate(g.iterrows()):
        y=2.9-li*0.95; f=lambda v:(v-mid)/1000
        ax.plot([f(t.ts),f(t.te)],[y,y],color=GR,lw=0.6,zorder=1)
        xs=[int(v) for v in t.exs.strip(",").split(",")]; xe=[int(v) for v in t.exe.strip(",").split(",")]
        for s_,e_ in zip(xs,xe):
            ax.add_patch(Rectangle((f(s_),y-0.12),f(e_)-f(s_),0.24,fc="#BBBBBB",ec="none",zorder=2))
            a_,b_=max(s_,t.cs),min(e_,t.ce)
            if b_>a_: ax.add_patch(Rectangle((f(a_),y-0.28),f(b_)-f(a_),0.56,fc=GR,ec="none",zorder=3))
        dr=1 if t.st=="+" else -1; ax.annotate("",xy=(f(t.tss)+dr*0.35,y+0.52),xytext=(f(t.tss),y+0.52),arrowprops=dict(arrowstyle="-|>",lw=0.7,color="k",mutation_scale=5),zorder=4); ax.plot([f(t.tss)]*2,[y+0.28,y+0.52],color="k",lw=0.7)
    ci=cp[(cp.c==ch)&(cp.s<mid+W)&(cp.e>mid-W)]
    for _,c_ in ci.iterrows(): ax.add_patch(Rectangle(((c_.s-mid)/1000,-0.55),(c_.e-c_.s)/1000,0.5,fc=CG,ec="none"))
    ax.axvline(0,color=CI,lw=1.4,zorder=5); ax.scatter([0],[3.75],marker="v",s=14,color=CI,zorder=6,clip_on=False)
    ax.set_xlim(-W/1000,W/1000); ax.set_ylim(-0.8,3.9); ax.set_yticks([-0.3,2.9] if i==0 else []); 
    if i==0: ax.set_yticklabels(["CpG island","Transcripts"],fontsize=6.5)
    ax.set_xticks([-3,-2,-1,0,1,2,3]); ax.tick_params(labelbottom=(i==n-1)); clean(ax)
    # table
    at=fig.add_subplot(gs[i+1,1]); at.axis("off"); at.set_xlim(0,1); at.set_ylim(0,1)
    gn=GN.get(j); gn=None if (isinstance(gn,str) and gn.startswith("ENSG")) else gn; gn=gn if isinstance(gn,str) and gn else (g.g.iloc[0] if len(g) else "—")
    mo=r.motif if len(r.motif)<=11 else r.motif[:10]+"…"
    tss_all=rf[(rf.c==ch)&(rf.ts<mid+20000)&(rf.te>mid-20000)]; tt=np.where(tss_all.st=="+",tss_all.ts,tss_all.te); dT=int(np.min(np.abs(tt-mid))) if len(tt) else None
    inI=ci[(ci.s<=mid)&(ci.e>=mid)]; dI=0 if len(inI) else (int(min(np.abs(np.r_[ci.s.values,ci.e.values]-mid))) if len(ci) else None)
    ln,fr,fo,Tj,sx,sy=arrays(j); k=int(np.sum(fo)); Nn=len(fo)
    at.text(0.0,0.62,str(gn),fontsize=7,fontweight="bold",va="center"); at.text(0.0,0.30,"%s:%.2f Mb"%(ch,mid/1e6),fontsize=6.5,va="center",color=GR)
    at.text(0.30,0.62,mo,fontsize=7,va="center"); at.text(0.30,0.30,"%d bp unit"%len(r.motif),fontsize=6.5,va="center",color=GR)
    at.text(0.50,0.62,"TSS %s"%("%d bp"%dT if dT is not None else "—"),fontsize=7,va="center"); at.text(0.50,0.30,"island %s"%("inside" if dI==0 else ("%d bp"%dI if dI is not None else "—")),fontsize=6.5,va="center",color=GR)
    at.text(0.74,0.62,"<20" if k<=20 else "%.1f%%"%(100*k/Nn),fontsize=7,va="center")
    at.text(0.87,0.62,"—" if k<=20 else "%.0f%%"%(100*r.frac_gained if "frac_gained" in r and np.isfinite(r.frac_gained) else float("nan")),fontsize=7,va="center")
axl=allax[-1]; axl.set_xlabel("Distance from repeat (kb)")
fig.legend(handles=[Patch(fc=CG,label="CpG island"),Patch(fc=GR,label="CDS"),Patch(fc="#BBBBBB",label="UTR / other exon"),Patch(fc=CI,label="Repeat locus"),Line2D([],[],color="k",lw=0.7,marker=">",ms=3,label="TSS (strand)")],loc="lower left",ncol=5,frameon=False,fontsize=6.5,bbox_to_anchor=(0.1,0.0),handlelength=1.2,columnspacing=1.2)
fig.text(0.985,0.032,"*share of outlier alleles that gained methylation; shown only where >20 outlier alleles",fontsize=6,ha="right",va="bottom",color=GR)
fig.canvas.draw(); _r=fig.canvas.get_renderer(); _inv=fig.transFigure.inverted()
fig.text(0.005,0.965,"A",fontsize=10,fontweight="bold",ha="left",va="top")
FG=OUT+"figs/"; PAL.save(fig,FG+"figS_incomplete_penetrance_loci.png",dpi=300); print("saved",n,list(Q.idx))
