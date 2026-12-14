# 295 Fig 3 audit views: random two-state and no-gap loci. For each locus: histogram of region mean (chosen / best candidate region) with cut, and mean methylation profile (outliers vs reference) across region +-10 CpGs. INTERNAL.
import os,sys,importlib.util,warnings;warnings.filterwarnings("ignore")
H=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,H);os.chdir(H)
import numpy as np,pandas as pd,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
sp=importlib.util.spec_from_file_location("h2",H+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
OUTD=os.environ.get("OUTD","g292");G=H+"outputs/cpg_all/"+OUTD+"/";SEED=int(os.environ.get("SEED","1"))
A=pd.read_csv(G+"audit_"+OUTD+"_INTERNAL.csv",index_col=0)
R=pd.concat([pd.read_csv(f) for f in sorted(__import__("glob").glob(G+"g292_regions_s*_INTERNAL.csv"))])
O=pd.concat([pd.read_csv(f) for f in sorted(__import__("glob").glob(G+"g292_outliers_s*_INTERNAL.csv"))])
K=pd.read_csv(h2.CA+os.environ.get("CALLS","run141_137k_all")+"_calls_INTERNAL.csv",usecols=["idx","dir","start","end"])
def window(j,region,up):
    # exact call window used by 292: overlap cluster of calls (per direction), CpGs covered by >=50% of the cluster's calls (best-5 fallback)
    dn=region.rstrip("0123456789");ci=int(region[len(dn):]);kd=K[(K.idx==j)&(K.dir==dn)].sort_values("start");cid=[];c=0;end=-1e18
    for st,en in zip(kd.start.values,kd.end.values):
        if st>end: c+=1
        cid.append(c);end=max(end,en)
    kg=kd[np.array(cid)==ci];cf=np.array([((kg.start.values<=u)&(kg.end.values>=u)).mean() for u in up]);inw=np.where(cf>=0.5)[0]
    if len(inw)<5:
        w5=np.convolve(cf,np.ones(5),"valid");s0=int(np.argmax(w5));inw=np.arange(s0,s0+5)
    return inw
rng=np.random.default_rng(SEED)
ts=rng.choice(A[A.status=="two_state"].index.values,10,replace=False)
if os.environ.get("LOCIFILE"):
    _L=[int(x) for x in open(os.environ["LOCIFILE"]).read().split()];_c=int(os.environ.get("CHUNK","0"));_L=(_L[_c*10:_c*10+10]*10)[:10];ts=np.array(_L)
ng=rng.choice(A[A.status=="no_gap"].index.values,10,replace=False)
fig,axs=plt.subplots(10,4,figsize=(12,22))
for col,(lab,loci) in enumerate([("two-state",ts),("no gap",ng)]):
    for i,j in enumerate(loci):
        r=R[(R.idx==j)&(~R.region.isin(["none","error"]))]
        r=r[r.chosen==True] if (r.chosen==True).any() else r.sort_values("n_assessed",ascending=False).head(1)
        r=r.iloc[0];uh,up,nm,cov=h2.matrix(j);f=np.where(cov>=h2.MINCOV,nm/np.maximum(cov,1),np.nan)
        inw=window(j,r.region,up);rm=np.nanmean(f[:,inw],1);ok=~np.isnan(rm)
        out=np.isin(uh,O[O.idx==j].hapid.values)
        a=axs[i,col*2];a.hist(rm[ok&~out],bins=25,range=(0,1),color="#B3B3B3");a.hist(rm[ok&out],bins=25,range=(0,1),color="#D55E00")
        if r.passed: a.axvline(r.cut,color="k",ls="--",lw=.8)
        a.set_yscale("log");a.set_title("%s idx %d %s n_out %s"%(lab,j,r.dir,int(r.n_out) if r.passed else 0),fontsize=7);a.tick_params(labelsize=6)
        b=axs[i,col*2+1];lo=max(0,inw.min()-10);hi=min(len(up),inw.max()+11);xs=np.arange(lo,hi)
        b.plot(xs,np.nanmean(f[ok&~out][:,lo:hi],0),color="#7a7a7a",lw=1)
        if out.any(): b.plot(xs,np.nanmean(f[out][:,lo:hi],0),color="#D55E00",lw=1)
        b.axvspan(inw.min()-.5,inw.max()+.5,color="#cccccc",alpha=.3);b.set_ylim(0,1);b.tick_params(labelsize=6)
fig.tight_layout();fig.savefig(H+"outputs/figs/fig3_audit_"+OUTD+os.environ.get("TAG","")+"_INTERNAL.png",dpi=110);print("saved",list(ts),list(ng))
