# 268h: do called alleles at the previous Fig 3 panel B example loci look like reference? Uses 268d output (hmm_seeded_fig3B). INTERNAL (haplotype-level).
import os,sys,time,importlib.util,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE)
import numpy as np,pandas as pd,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
while "FINISHED" not in open(HERE+"logs/hmm_seeded_fig3B.log").read():time.sleep(15)
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
CA=h2.CA;A=pd.read_csv(CA+"hmm_seeded_fig3B_INTERNAL.csv");K=pd.read_csv(CA+"run141_137k_all_calls_INTERNAL.csv");FL=5;rows=[]
loci=list(A.idx.unique());fig,ax=plt.subplots(len(loci),3,figsize=(9,2.1*len(loci)),sharey=True,squeeze=False)
for r,j in enumerate(loci):
    a=A[A.idx==j].set_index("hapid");kk=K[K.idx==j];uh,up,nm,cov=h2.matrix(j)
    lo,hi=kk.start.min(),kk.end.max();inw=np.where((up>=lo)&(up<=hi))[0];aa,bb=max(inw.min()-FL,0),min(inw.max()+FL+1,len(up))
    cv=cov[:,aa:bb];f=np.where(cv>=h2.MINCOV,nm[:,aa:bb]/np.maximum(cv,1),np.nan);keep=np.isfinite(f).mean(1)>=0.3;uh2=uh[keep];f=f[keep]
    m=a.reindex(uh2);seed=m.seed.values==1;sup=seed&(m.hmm.values==1);uns=seed&(m.hmm.values==0);ref=~seed&(m.hmm.values==0)
    p0=np.nanmedian(f[ref],axis=0);dev=np.nanmean(np.abs(f-p0[None,:]),axis=1)
    rows.append(dict(idx=j,called=int(seed.sum()),supported=int(sup.sum()),unsupported=int(uns.sum()),dev_sup=float(np.nanmedian(dev[sup])) if sup.any() else np.nan,dev_uns=float(np.nanmedian(dev[uns])) if uns.any() else np.nan,dev_ref=float(np.nanmedian(dev[ref])),uns_within_ref_p90=float(np.mean(dev[uns]<=np.nanpercentile(dev[ref],90))) if uns.any() else np.nan))
    x=np.arange(f.shape[1])
    for c,(msk,t,col) in enumerate([(sup,"called, HMM-supported","#D55E00"),(uns,"called, HMM-unsupported","#E69F00"),(ref,"reference","#888888")]):
        for row in f[np.where(msk)[0][:8]]:ax[r,c].plot(x,row,color=col,lw=0.7,alpha=0.85)
        ax[r,c].plot(x,p0,color="black",lw=1.1,ls="--");ax[r,c].set_ylim(0,1);ax[r,c].tick_params(labelsize=7)
        if r==0:ax[r,c].set_title(t,fontsize=8,color=col)
        if c==0:ax[r,c].set_ylabel("locus %d"%j,fontsize=7)
fig.tight_layout();fig.savefig(HERE+"outputs/figs/fig3B_called_vs_hmm_INTERNAL.png",dpi=150)
pd.DataFrame(rows).to_csv(CA+"fig3B_called_vs_hmm_INTERNAL.csv",index=False);print(pd.DataFrame(rows).round(3).to_string(index=False),flush=True);print("FINISHED",flush=True)
