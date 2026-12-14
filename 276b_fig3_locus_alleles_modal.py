# 276 per-locus allele view in the Fig 3 panel B format (summary line on top, heatmap blocks per class, colour bar). INTERNAL (allele-level).
import os,sys,importlib.util,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE);os.chdir(HERE)
import numpy as np,pandas as pd,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
CM=LinearSegmentedColormap.from_list("meth",["#FFF7E0","#F2C14E","#C26A12","#5A2A05"]);CM.set_bad("white")
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
j=int(os.environ.get("LOCUS","4370"));RULE=os.environ.get("RULE","rule5_alleles_INTERNAL.csv")
R=pd.read_csv(h2.CA+RULE);R=R[R.idx==j].set_index("hapid");K=pd.read_csv(h2.CA+"run141_137k_all_calls_INTERNAL.csv");kk=K[K.idx==j]
uh,up,nm,cov=h2.matrix(j);f=np.where(cov>=h2.MINCOV,nm/np.maximum(cov,1),np.nan)
kg=kk[kk.grp==int(kk.grp.mode()[0])];cf=np.array([((kg.start.values<=u)&(kg.end.values>=u)).mean() for u in up]);inreg=np.where(cf>=0.5)[0]
if len(inreg)<5:
    w5=np.convolve(cf,np.ones(5),"valid");s0=int(np.argmax(w5));inreg=np.arange(s0,s0+5)
inreg=np.arange(inreg.min(),inreg.max()+1)
c0=max(inreg[0]-12,0);c1=min(inreg[-1]+13,len(up));cols=np.arange(c0,c1);cols=np.array([c for c in cols if np.isfinite(f[:,c]).mean()>=0.5]);ii=[i for i,c in enumerate(cols) if c in set(inreg)]
print("region CpGs",len(inreg),"bp",int(up[inreg[0]]),int(up[inreg[-1]]),"shown",len(cols))
r=R.reindex(uh);has=r.rule_class.notna().values&(np.isfinite(f[:,inreg]).sum(1)>=max(3,int(0.6*len(inreg))))
out=(r.rule_class.values=="outlier")&has;sub=(r.subthreshold.values==True)&~out&has;ref=has&~out
pr=np.nanmean(f[ref][:,inreg],0);d=np.nanmean(f[:,inreg]-pr[None,:],axis=1)
G="#009E73";L="#CC79A7";I="#E69F00";Rg="#7a7a7a"
cls=[("Reference",ref,Rg,60),("Outlier: loss",out&(d<0),L,30),("Outlier: gain",out&(d>=0),G,30)];cls=[c for c in cls if c[1].sum()>0]
rng=np.random.default_rng(5);fig=plt.figure(figsize=(7.5,3.4+1.6*len(cls)));gs=fig.add_gridspec(1+len(cls),2,height_ratios=[2.2,3]+[1.5]*(len(cls)-1),width_ratios=[40,1],hspace=0.12,wspace=0.04)
at=fig.add_subplot(gs[0,0]);xs=np.arange(len(cols));at.axvspan(ii[0]-.5,ii[-1]+.5,color="#cccccc",alpha=.25,lw=0)
for nme,mk,col,_ in cls:
    if mk.sum()<1:continue
    at.plot(xs,np.nanmean(f[mk][:,cols],0),color=col,lw=1.6,label="%s (n=%d)"%(nme,mk.sum()))
    if nme=="Reference":at.fill_between(xs,np.nanpercentile(f[mk][:,cols],25,0),np.nanpercentile(f[mk][:,cols],75,0),color="#BDBDBD",alpha=.5,lw=0)
at.set_ylim(0,1);at.set_ylabel("Methylation (mean)",fontsize=7);at.set_xticks([]);at.legend(fontsize=6,frameon=False,ncol=1,loc="upper left",bbox_to_anchor=(1.01,1.0));at.tick_params(labelsize=6);[at.spines[s].set_visible(False) for s in ("top","right")]
at.set_title("Locus %d: called region (shaded) plus 12 flanking CpGs; band = reference IQR"%j,fontsize=7,loc="left")
axes=[fig.add_subplot(gs[1+i,0]) for i in range(len(cls))]
for a,(nme,mk,col,N) in zip(axes,cls):
    idx=np.where(mk)[0]
    if len(idx)==0:a.axis("off");continue
    s=rng.choice(idx,min(N,len(idx)),replace=False);s=s[np.argsort(np.nanmean(f[s][:,inreg],1))]
    im=a.imshow(np.ma.masked_invalid(f[s][:,cols]),aspect="auto",cmap=CM,vmin=0,vmax=1,interpolation="nearest")
    a.set_yticks([]);a.set_xticks([]);[sp_.set_visible(False) for sp_ in a.spines.values()]
    a.text(-0.01,0.5,nme+"\n(n=%d, %d shown)"%(mk.sum(),len(s)),transform=a.transAxes,ha="right",va="center",fontsize=6,color=col)
    a.plot([ii[0]/len(cols),(ii[-1]+1)/len(cols)],[1.03,1.03],transform=a.transAxes,color=col,lw=3,clip_on=False)
axes[-1].set_xlabel("CpGs 5 to 3 (bar above each block = called region); white = no coverage",fontsize=7)
cax=fig.add_subplot(gs[1:,1]);fig.colorbar(im,cax=cax).set_label("Methylation fraction",fontsize=7);cax.tick_params(labelsize=6)
fig.savefig(HERE+"outputs/figs/locus%d_alleles_INTERNAL.png"%j,dpi=140,bbox_inches="tight");print("saved")
