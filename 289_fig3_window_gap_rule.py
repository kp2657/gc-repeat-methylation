# 289 Fig 3 window-based classification with GAP rule (no +-1kb scan)
# per locus: each overlap cluster of calls (pooled over ancestry, per direction, >=5 calls) is a candidate region; call window -> direction from reference -> region mean of ALL assessed alleles ->
# gap rule: outlier cluster beyond an (almost) empty gap bin on the outlier side; else locus = no two-state split
import os,sys,importlib.util,warnings
warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE);os.chdir(HERE)
import numpy as np,pandas as pd
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
K=pd.read_csv(h2.CA+"run141_137k_all_calls_INTERNAL.csv")
NB=25;MINCL=10;MAXFRAC=0.10;GAPF=0.5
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
LOCI=[int(x) for x in os.environ.get("LOCI","1802,5395,4370,3083").split(",")]
MINCALLS=5
rows=[]
for j in LOCI:
    uh,up,nm,cov=h2.matrix(j);f=np.where(cov>=h2.MINCOV,nm/np.maximum(cov,1),np.nan)
    kk=K[K.idx==j];best=None;cand=[]
    # candidate regions: pool calls across ancestry groups ("grp" = ancestry), split by direction,
    # merge overlapping calls into clusters; each cluster with >=MINCALLS calls is a candidate region
    clusters=[]
    for dn,kd in kk.groupby("dir"):
        kd=kd.sort_values("start");cid=np.zeros(len(kd),int);c=0;end=-1e18
        for n_,(st,en) in enumerate(zip(kd.start.values,kd.end.values)):
            if st>end: c+=1
            cid[n_]=c;end=max(end,en)
        for ci in np.unique(cid): clusters.append(("%s%d"%(dn,ci),kd[cid==ci]))
    for gi,kg in clusters:
        if len(kg)<MINCALLS: continue
        cf=np.array([((kg.start.values<=u)&(kg.end.values>=u)).mean() for u in up]);inw=np.where(cf>=0.5)[0]
        if len(inw)<5:
            w5=np.convolve(cf,np.ones(5),"valid");s0=int(np.argmax(w5));inw=np.arange(s0,s0+5)
        rm=np.nanmean(f[:,inw],1);ok=~np.isnan(rm)
        gain=np.nanmedian(rm[ok])<=0.5   # direction from all assessed alleles
        t,h=gap(rm[ok],gain)
        nout=int((ok&((rm>=t) if gain else (rm<=t))).sum()) if t is not None else 0
        cand.append((gi,len(kg),"gain" if gain else "loss",int(inw.min()),int(inw.max()),"none" if t is None else round(t,2),nout))
        print(j,"grp",gi,"calls",len(kg),"gain" if gain else "loss","CpG",int(inw.min()),"-",int(inw.max()),"cut","none" if t is None else round(t,2),"outliers",nout,flush=True)
        if t is not None and (best is None or nout>best[0]): best=(nout,gi,rm,ok,gain,t)
    if best is None:
        lab=np.where(np.isnan(np.nanmean(f,1)),"unassessed","reference");v="no_gap"
    else:
        nout,gi,rm,ok,gain,t=best;out=ok&((rm>=t) if gain else (rm<=t))
        lab=np.where(~ok,"unassessed",np.where(out,"outlier_"+("gain" if gain else "loss"),"reference"));v="two_state region %s"%gi
    pd.DataFrame({"idx":j,"hapid":uh,"allele_class":lab}).to_csv(h2.CA+"rule289_locus%d_INTERNAL.csv"%j,index=False)
    rows.append((j,v,len(cand),sum(c[5]!="none" for c in cand)))
    print(j,"VERDICT",v,"| candidate regions",len(cand),"passing",sum(c[5]!="none" for c in cand),flush=True)
pd.DataFrame(rows,columns=["idx","verdict","n_regions","n_passing"]).to_csv(h2.CA+"rule289_summary_INTERNAL.csv",index=False)
