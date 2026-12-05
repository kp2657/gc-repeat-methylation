# 268f effect-size gate of 268d moves: (1) held-out reference false-positive rate, (2) profile match of promoted vs called, (3) effect-size distribution, (4) coverage confound
import os,sys,importlib.util,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE)
import numpy as np,pandas as pd
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
CA=h2.CA;K=pd.read_csv(CA+"run141_137k_all_calls_INTERNAL.csv");A=pd.read_csv(CA+"hmm_seeded_alleles_INTERNAL.csv");PC=0.99;FLANK=5;MINSEED=3
rows=[]
for j in sorted(A.idx.unique()):
    kk=K[K.idx==j];a=A[A.idx==j].set_index("hapid")
    uh,up,nm,cov=h2.matrix(j);lo,hi=kk.start.min(),kk.end.max();inw=np.where((up>=lo)&(up<=hi))[0]
    aa,bb=max(inw.min()-FLANK,0),min(inw.max()+FLANK+1,len(up));pos=up[aa:bb];cv=cov[:,aa:bb]
    f=np.where(cv>=h2.MINCOV,nm[:,aa:bb]/np.maximum(cv,1),np.nan);keep=np.isfinite(f).mean(1)>=0.8;uh2=uh[keep];f=f[keep];cv=cv[keep]
    seed=a.reindex(uh2).seed.values==1;ref=~seed
    p0c,tau2=h2.baseline(f[ref],cv[ref])
    dev=np.nanmean(np.abs(f-p0c[None,:]),axis=1)            # mean abs deviation over window
    called_med=np.nanmedian(dev[seed]);mv=a.reindex(uh2).move.values;prom=mv=="promoted";dem=mv=="demoted"
    # (1) held-out FP: baseline from half the non-called, test other half, outlier profile from seeds (gain only, rough)
    idx=np.where(ref)[0];tr=idx[::2];te=idx[1::2];p0h,t2h=h2.baseline(f[tr],cv[tr])
    mo=p0c.copy()
    for ci in range(len(pos)):
        v=f[seed,ci];v=v[np.isfinite(v)]
        if len(v)>=MINSEED: mo[ci]=np.median(v)
    fp=0
    if np.abs(mo-p0h).max()>=0.05:
        P=h2.post(f[te],cv[te],p0h,t2h,mo-p0h,1);fp=int(np.mean([h2.maxrun(P[i:i+1]>=PC)>=h2.MINRUN for i in range(len(te))])*len(te)) if hasattr(h2,"maxrun") else -1
    corr=np.nan
    if prom.sum()>=3:
        d_s=np.nanmedian(f[seed]-p0c[None,:],axis=0);d_p=np.nanmedian(f[prom]-p0c[None,:],axis=0);ok=np.isfinite(d_s)&np.isfinite(d_p);corr=np.corrcoef(d_s[ok],d_p[ok])[0,1] if ok.sum()>3 else np.nan
    gate=prom&(dev>=called_med);gate50=prom&(dev>=0.75*called_med)
    ex=np.where(gate)[0][:5];exr=np.where(prom&~gate)[0][:5]
    np.savez(CA+"hmm_gate_examples_%d_INTERNAL.npz"%j,pos=pos,p0c=p0c,mo=mo,f_gate=f[ex],f_rej=f[exr],f_called=f[np.where(seed)[0][:5]],f_ref=f[np.where(ref&~prom)[0][:5]])
    rows.append(dict(idx=j,ngate=int(gate.sum()),ngate75=int(gate50.sum()),nseed=int(seed.sum()),nref=int(ref.sum()),nprom=int(prom.sum()),ndem=int(dem.sum()),dev_called_med=called_med,dev_prom_med=np.nanmedian(dev[prom]) if prom.sum() else np.nan,dev_ref_med=np.nanmedian(dev[ref&~prom]),prom_frac_of_called_dev=float(np.mean(dev[prom]>=0.5*called_med)) if prom.sum() else np.nan,profile_corr=corr,heldout_fp=fp,heldout_n=len(te),cov_prom=np.nanmedian(cv[prom].mean(1)) if prom.sum() else np.nan,cov_ref=np.nanmedian(cv[ref&~prom].mean(1))))
    pd.DataFrame(rows).to_csv(CA+"hmm_gated_INTERNAL.csv",index=False);print("val locus",j,flush=True)
print("FINISHED",flush=True)
