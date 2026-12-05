import sys,os;sys.path.insert(0,os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline'));import fontguard
import os,sys

import glob,numpy as np,pandas as pd,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
D=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(D);sys.path.insert(0,D)
from config import IN,OUT
F=OUT+"figs/"
COL={"afr":"#0072B2","eur":"#009E73","amr":"#CC79A7","eas":"#56B4E9","sas":"#555555"};G=list(COL)
H=os.path.expanduser("~");P=IN+"trgt_parsed/";A=H+"/cohort_v2/arrays/";AR=H+"/cohort_v2/arrays_roi/";HL=H+"/cohort_v2/arrays_hp_len/";GAP=3;MINR=3;MINC=5
pers=[int(l.strip()) for l in open(H+"/trgt_parsed/persons.txt")];spers=[l.strip() for l in open(A+"persons.txt")];si={p:i for i,p in enumerate(spers)};sel=np.array([si[str(p)] for p in pers]);npers=len(pers)
anc=pd.read_csv(OUT+"fig1/person_covariates.csv").anc.values
ld=lambda f:np.load(f,mmap_mode="r")[sel]
l1=ld(HL+"l1.npy");l2=ld(HL+"l2.npy");n1=ld(A+"n1.npy");n2=ld(A+"n2.npy");m1=ld(AR+"fm1.npy");m2=ld(AR+"fm2.npy");c1=ld(AR+"fc1.npy");c2=ld(AR+"fc2.npy")
Lg=np.load(P+"long_len_loci_major.npy",mmap_mode="r");Sh=np.load(P+"short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")];mot=[b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0] for b in bed];mlen=np.array([len(m) for m in mot])
def locus(j):
    L=np.asarray(Lg[j],float)/mlen[j];S=np.asarray(Sh[j],float)/mlen[j];a=np.asarray(l1[:,j],float);b=np.asarray(l2[:,j],float);r1=np.asarray(n1[:,j]);r2=np.asarray(n2[:,j]);cA=np.asarray(c1[:,j],float);cB=np.asarray(c2[:,j],float);mA=np.asarray(m1[:,j],float);mB=np.asarray(m2[:,j],float)
    okb=(r1>=MINR)&(r2>=MINR)&~np.isnan(a)&~np.isnan(b)&~np.isnan(L)&~np.isnan(S)&(cA>=MINC)&(cB>=MINC);gap=L-S;hom=okb&(gap<=0);conf=okb&(gap>GAP);longA=a>=b;pid=np.arange(npers)
    mlong=np.where(longA,mA,mB);clong=np.where(longA,cA,cB);mshort=np.where(longA,mB,mA);cshort=np.where(longA,cB,cA)
    ln=np.concatenate([L[hom],L[hom],L[conf],S[conf]]);mc=np.concatenate([mA[hom],mB[hom],mlong[conf],mshort[conf]]);cc=np.concatenate([cA[hom],cB[hom],clong[conf],cshort[conf]]);pp=np.concatenate([pid[hom],pid[hom],pid[conf],pid[conf]])
    fr=mc/np.maximum(cc,1);ac=anc[pp];keep=(cc>0)&np.isfinite(ln)&np.isfinite(fr);return ln,fr,ac,keep
def draw(a_,x,y,col,rng,fit=False):
    s_=rng.choice(len(x),min(2500,len(x)),replace=False);a_.scatter(x[s_],y[s_],s=2,color=col,alpha=.08,lw=0,rasterized=True);xr=np.round(x).astype(int)
    for v in np.unique(xr):
        k=xr==v
        if k.sum()>20:mu=y[k].mean();se=y[k].std(ddof=1)/np.sqrt(k.sum());a_.errorbar(v,mu,yerr=1.96*se,fmt="o",ms=2.5,color=col,ecolor=col,elinewidth=.6,capsize=0,zorder=3)
    if fit:
        from scipy.optimize import curve_fit
        vs=[];ms=[];ses=[]
        for v in np.unique(xr):
            k=xr==v
            if k.sum()>20: vs.append(v);ms.append(y[k].mean());ses.append(max(y[k].std(ddof=1)/np.sqrt(k.sum()),1e-3))
        vs=np.array(vs,float);ms=np.array(ms);ses=np.array(ses)
        lg_=lambda xx,a0,b0,c0,d0:a0+(b0-a0)/(1+np.exp(-(xx-c0)/d0))
        try:
            p0=[ms[:2].mean(),ms[-2:].mean(),np.median(vs),max((vs.max()-vs.min())/10,0.5)]
            pf,_=curve_fit(lg_,vs,ms,p0=p0,sigma=ses,maxfev=20000)
            gx=np.linspace(vs.min(),vs.max(),400); a_.plot(gx,lg_(gx,*pf),color='k',lw=1.1,zorder=4)
        except Exception as e_: print('fit failed',e_,flush=True)
    for s in("top","right"):a_.spines[s].set_visible(False)
rng=np.random.default_rng(1)
# F: example locus by ancestry
J=4893;ln,fr,ac,keep=locus(J);xmax=float(np.nanpercentile(ln[keep],99.5))*1.05
fig=plt.figure(figsize=(3.7,3.0));sd=fig.add_gridspec(2,3,hspace=0.55,wspace=0.16);axs=[]
for i,g in enumerate(G):
    a_=fig.add_subplot(sd[i//3,i%3],sharey=axs[0] if axs else None,sharex=axs[0] if axs else None);axs.append(a_)
    m=keep&(ac==g);draw(a_,ln[m],fr[m],COL[g],rng);a_.set_xlim(0,xmax);a_.set_ylim(0,1.02);a_.set_title("%s (n = %s)"%(g.upper(),format(int(m.sum()),",")),loc="left",fontsize=8)
    if i in(0,3):a_.set_ylabel("Region methylation")
    else:a_.tick_params(labelleft=False)
    if i>=2:a_.set_xlabel("Repeat units")
    else:a_.tick_params(labelbottom=False)
lg=fig.add_subplot(sd[1,2]);lg.axis("off");lg.text(0,0.9,"%s:%s"%(bed[J][0],format(int(bed[J][1]),","))+chr(10)+"%s repeat"%mot[J],fontsize=8,fontweight="bold",va="top",transform=lg.transAxes)
fig.savefig(F+"fig2v5_F.png",dpi=300,bbox_inches="tight");print("F saved",flush=True)
# G: four underlying-data examples, pooled ancestry
ex=[(1430,"Step-off","#0072B2"),(9220,"Step-off","#0072B2"),(4863,"Graded","#E69F00"),(4859,"Graded","#E69F00")]
fig=plt.figure(figsize=(3.7,3.0));sd=fig.add_gridspec(2,2,hspace=0.6,wspace=0.28)
for i,(j,t,col) in enumerate(ex):
    ln,fr,ac,keep=locus(j);m=keep&np.isin(ac,G);a_=fig.add_subplot(sd[i//2,i%2]);draw(a_,ln[m],fr[m],col,rng,fit=True)
    a_.set_title("%s (%s:%s)"%(t,bed[j][0],format(int(bed[j][1]),",")),loc="left",fontsize=8,color=col,fontweight="bold")
    if i%2==0:a_.set_ylabel("Region methylation")
    if i>=2:a_.set_xlabel("Repeat units")
    print("G",j,int(m.sum()),flush=True)
fig.savefig(F+"fig2v5_G.png",dpi=300,bbox_inches="tight");print("G saved",flush=True)
