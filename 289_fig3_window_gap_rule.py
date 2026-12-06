# 289 Fig 3 window-based classification with GAP rule (no +-1kb scan)
# per locus: modal call window -> direction from reference -> region mean of ALL assessed alleles ->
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
rows=[]
for j in LOCI:
    uh,up,nm,cov=h2.matrix(j);f=np.where(cov>=h2.MINCOV,nm/np.maximum(cov,1),np.nan)
    kk=K[K.idx==j];kg=kk[kk.grp==int(kk.grp.mode()[0])]
    cf=np.array([((kg.start.values<=u)&(kg.end.values>=u)).mean() for u in up]);inw=np.where(cf>=0.5)[0]
    if len(inw)<5:
        w5=np.convolve(cf,np.ones(5),"valid");s0=int(np.argmax(w5));inw=np.arange(s0,s0+5)
    rm=np.nanmean(f[:,inw],1);ok=~np.isnan(rm)
    called=set((kg.person.astype(np.int64)*2+(kg.hap.astype(int)-1)).tolist())
    isref=np.array([u not in called for u in uh])
    refmed=np.nanmedian(rm[ok&isref]);gain=refmed<=0.5
    t,h=gap(rm[ok],gain)
    out=ok&((rm>=t) if gain else (rm<=t)) if t is not None else np.zeros(len(uh),bool)
    lab=np.where(~ok,"unassessed",np.where(out,"outlier_"+("gain" if gain else "loss"),"reference"))
    pd.DataFrame({"idx":j,"hapid":uh,"region_mean":rm,"allele_class":lab}).to_csv(h2.CA+"rule289_locus%d_INTERNAL.csv"%j,index=False)
    rows.append((j,"gain" if gain else "loss",round(refmed,2),int(ok.sum()),"none" if t is None else round(t,2),int(out.sum())))
    print(j,"gain" if gain else "loss","refmed",round(refmed,2),"n",int(ok.sum()),"cut","none" if t is None else round(t,2),"outliers",int(out.sum()),"hist",h.tolist(),flush=True)
pd.DataFrame(rows,columns=["idx","dir","ref_median","n_assessed","cut","n_outlier"]).to_csv(h2.CA+"rule289_summary_INTERNAL.csv",index=False)
