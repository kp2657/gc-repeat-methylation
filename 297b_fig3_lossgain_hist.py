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

# 297 loss/gain asymmetry diagnostic (2026-12-06). For a random sample of candidate regions of each direction (+ all passing),
# recompute allele region means exactly as 292 (window, MINOBS) and record shape statistics in a MIRRORED frame
# (loss: x; gain: 1-x, so the body is near 1 and outliers go toward 0 for both). INTERNAL.
MINOBS=float(os.environ.get("MINOBS","0.3"));NS=int(os.environ.get("NS","300"))
R2=R[~R.region.isin(["none","error"])].copy()
rng=np.random.default_rng(7);pick=[]
for d in ("gain","loss"):
    sub=R2[R2.dir==d];pas=sub[sub.passed==True];oth=sub[sub.passed!=True]
    pick.append(pas);pick.append(oth.iloc[rng.choice(len(oth),min(NS,len(oth)),replace=False)])
P=pd.concat(pick);SH=int(os.environ.get("SHARD","0"));NSH=int(os.environ.get("NSH","1"));P=P.iloc[SH::NSH];rows=[];NB=25
for t,r in enumerate(P.itertuples()):
    try:
        uh,up,nm,cov=h2.matrix(r.idx);f=np.where(cov>=h2.MINCOV,nm/np.maximum(cov,1),np.nan)
        inw=window(r.idx,r.region,up);nobs=np.isfinite(f[:,inw]).sum(1)
        ok=nobs>=max(3,int(np.ceil(MINOBS*len(inw))));rm=np.nanmean(f[:,inw],1)[ok];no=nobs[ok]/len(inw)
        x=1-rm if r.dir=="gain" else rm          # mirrored: body high, outliers low
        med=np.median(x);h,_=np.histogram(x,bins=NB,range=(0,1))
        sm=np.convolve(np.pad(h.astype(float),1,mode="edge"),np.ones(3)/3,"valid")
        best=np.inf;bt=0
        for g in range(1,NB-1):
            st=sm[:g];sb=sm[g+1:]
            if st.max()<=0 or sb.max()<=0: continue
            q=sm[g]/min(st.max(),sb.max())
            if q<best: best=q;bt=int(h[:g].sum())
        rows.append(dict(idx=r.idx,region=r.region,dir=r.dir,passed=bool(r.passed==True),n=len(x),med=med,iqr=float(np.subtract(*np.percentile(x,[75,25]))),
            far03=float((x<med-0.3).mean()),far05=float((x<med-0.5).mean()),n_far03=int((x<med-0.3).sum()),
            gapq=best,tail_at_gap=bt,at_edge=float((x>=0.96).mean()),nobs_med=float(np.median(no)),h=" ".join(map(str,np.histogram(rm,bins=NB,range=(0,1))[0]))))
    except Exception as e: rows.append(dict(idx=r.idx,region=r.region,dir=r.dir,err=str(e)[:80]))
    if t%50==0: print("prog",t,len(P),flush=True)
pd.DataFrame(rows).to_csv(G+"diag297b_s%d_INTERNAL.csv"%SH,index=False);print("done",len(rows))
