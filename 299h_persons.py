# 299: per-CpG dump of the same candidate regions as 292 (DUMPONLY=1 stops before the gap rule). Saves f (alleles x region CpGs), pos.
# 292 Fig 3 full run of the window-based gap rule (from 289), sharded and resumable.
# Universe: Fig 2 variable set (taxonomy_final218 with nd>=4; 11,258) with run calls. Candidate regions = overlap clusters of calls
# pooled across ancestry, per direction, >=5 calls. Gap rule: outlier cluster >=10 alleles, <=5% of assessed alleles, >=3 persons.
# Outputs per shard: g292_regions_s<k>_INTERNAL.csv (one row per locus x region), g292_outliers_s<k>_INTERNAL.csv (outlier alleles at the chosen region).
import os,sys,time,importlib.util,warnings,glob
warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE);os.chdir(HERE)
import numpy as np,pandas as pd
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
# h2.matrix -> build_XY (153a) looks up the locus in the FILTERED call table (run141_137k) only to label called alleles; matrix() uses just the
# person list. Loci without filtered calls raised KeyError (1,455 loci in the first g292b pass). Default to an empty call set.
import collections as _co
h2.b.g=_co.defaultdict(lambda: pd.DataFrame(columns=["idx","person","hap"]),h2.b.g)
SH=int(os.environ.get("SHARD","0"));NS=int(os.environ.get("NSH","4"));MINCALLS=int(os.environ.get('MINCALLS','5'));MINPERS=3;MINOBS=float(os.environ.get('MINOBS','0.5'))
OUTD=HERE+"outputs/cpg_all/"+os.environ.get("OUTD","g292")+"/";os.makedirs(OUTD,exist_ok=True)
D=HERE+"outputs/run_2026-12-01/"
if os.environ.get("UNIV","fig2")=="fig1":   # Fig 1 variable repeats (00_variable_set.py -> fig1/variable_repeat_flags.csv; 11,261)
    from config import OUT as _OUT
    _v=pd.read_csv(_OUT+"fig1/variable_repeat_flags.csv");U=set(_v[_v.variable==1].bed_idx)
else:   # provisional: Fig 2 variable set (11,258)
    t=pd.read_csv(D+"taxonomy_final218_INTERNAL.csv").merge(pd.read_csv(D+"ndistinct_all_INTERNAL.csv")[["idx","nd"]],on="idx")
    U=set(t[t.nd>=4].idx)
# CALLS: run141_all = extended depth-aware run calls, unfiltered (141a; 1,506,152 calls, 9,588 loci).
#        run141_137k_all = after per-call reference filter (135b) and 5% mode filter (137b) (provisional run).
K=pd.read_csv(h2.CA+os.environ.get("CALLS","run141_137k_all")+"_calls_INTERNAL.csv",usecols=["idx","dir","start","end","person","hap"])
K=K[K.idx.isin(U)]
NB=25;MINCL=10;MAXFRAC=0.05;GAPF=0.5
def gap(x,gain):
    h,e=np.histogram(x,bins=NB,range=(0,1));N=h.sum();best=None
    sm=np.convolve(np.pad(h.astype(float),1,mode="edge"),np.ones(3)/3,"valid")  # 3-bin smoothing, edges replicated
    order=range(NB-1,0,-1) if gain else range(0,NB-1)
    for g in order:
        tail=h[g+1:] if gain else h[:g]
        st=sm[g+1:] if gain else sm[:g];sb=sm[:g] if gain else sm[g+1:]
        if tail.size==0 or sb.size==0: continue
        ts=tail.sum()
        if ts<MINCL or ts>MAXFRAC*N or st.max()<MINCL: continue   # outer cluster: >=10 alleles, <=10% of alleles, smoothed peak >=10
        if sm[g]<=GAPF*st.max() and sm[g]<=GAPF*sb.max():         # gap bin <= half of both neighbouring peaks
            if best is None or sm[g]<sm[best]: best=g
    if best is None: return None,h
    return float(e[best+1] if gain else e[best]),h

loci=sorted(K.idx.unique())
if os.environ.get("LOCIFILE"): _L=set(pd.read_csv(os.environ["LOCIFILE"]).idx);loci=[j for j in loci if j in _L]   # restrict to a locus list
mine=[j for k,j in enumerate(loci) if k%NS==SH]
RF=OUTD+"g292_regions_s%d_INTERNAL.csv"%SH;OF=OUTD+"g292_outliers_s%d_INTERNAL.csv"%SH
done=set(pd.read_csv(RF).idx) if os.path.exists(RF) else set()
print("universe",len(U),"call loci",len(loci),"shard",SH,"todo",len(mine)-len(done),flush=True)
t0=time.time();n=0
for j in mine:
    if j in done: continue
    if os.environ.get("DUMPONLY") and glob.glob(os.environ["DUMPD"]+"/%d_*"%j): continue
    rows=[];best=None
    try:
        uh,up,nm,cov=h2.matrix(j);f=np.where(cov>=h2.MINCOV,nm/np.maximum(cov,1),np.nan)
        kk=K[K.idx==j]
        for dn,kd in kk.groupby("dir"):
            kd=kd.sort_values("start");cid=[];c=0;end=-1e18
            for st,en in zip(kd.start.values,kd.end.values):
                if st>end: c+=1
                cid.append(c);end=max(end,en)
            cid=np.array(cid)
            for ci in np.unique(cid):
                kg=kd[cid==ci]
                if len(kg)<MINCALLS: continue
                cf=np.array([((kg.start.values<=u)&(kg.end.values>=u)).mean() for u in up]);inw=np.where(cf>=0.5)[0]
                if len(inw)<5:
                    if len(cf)<5: continue
                    w5=np.convolve(cf,np.ones(5),"valid");s0=int(np.argmax(w5));inw=np.arange(s0,s0+5)
                nobs=np.isfinite(f[:,inw]).sum(1);rm=np.nanmean(f[:,inw],1)
                ok=nobs>=max(3,int(np.ceil(MINOBS*len(inw))))   # allele assessed only if >=MINOBS of region CpGs (and >=3) observed; low-observation alleles gave spurious 0/1 region means
                if os.environ.get("DUMPD"):   # optional: save per-allele region mean + observed-CpG count for calibration (off by default)
                    os.makedirs(os.environ["DUMPD"],exist_ok=True);np.savez_compressed(os.environ["DUMPD"]+"/%d_%s%d.npz"%(j,dn,ci),rm=rm[ok].astype(np.float16),nobs=nobs[ok].astype(np.int16),ncpg=len(inw),ncalls=len(kg),f=f[ok][:,inw].astype(np.float16),pos=np.asarray(up)[inw],uh=np.asarray(uh)[ok])
                    if os.environ.get("DUMPONLY"): continue
                if ok.sum()<50: continue
                gain=np.nanmedian(rm[ok])<=0.5;tc,h=gap(rm[ok],gain)
                out=ok&((rm>=tc) if gain else (rm<=tc)) if tc is not None else np.zeros(len(uh),bool)
                npers=len(np.unique(uh[out]//2))
                if tc is not None and npers<MINPERS: tc=None;out[:]=False
                r=dict(idx=j,region="%s%d"%(dn,ci),call_dir=dn,ncalls=len(kg),cpg_lo=int(up[inw.min()]),cpg_hi=int(up[inw.max()]),ncpg=len(inw),
                       n_assessed=int(ok.sum()),dir="gain" if gain else "loss",cut=tc,n_out=int(out.sum()),n_out_pers=npers,passed=tc is not None)
                rows.append(r)
                if tc is not None and (best is None or out.sum()>best[0]): best=(int(out.sum()),r["region"],uh[out],r["dir"])
        if not rows: rows=[dict(idx=j,region="none",passed=False)]
        for r in rows: r["chosen"]=best is not None and r.get("region")==best[1]
        if best is not None:
            pd.DataFrame({"idx":j,"hapid":best[2],"region":best[1],"dir":best[3]}).to_csv(OF,mode="a",header=not os.path.exists(OF),index=False)
    except Exception as e:
        rows=[dict(idx=j,region="error",passed=False,note=str(e)[:80])]
    pd.DataFrame(rows).to_csv(RF,mode="a",header=not os.path.exists(RF),index=False)
    n+=1
    if n%25==0: print("shard",SH,"done",n,"of",len(mine)-len(done),"elapsed min",round((time.time()-t0)/60,1),flush=True)
print("SHARD DONE",SH,flush=True)
