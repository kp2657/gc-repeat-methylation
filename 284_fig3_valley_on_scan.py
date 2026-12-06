# 284 Fig 3 allele classification: scan-significant (FDR 10%, direction from call-window reference) -> valley cut on region mean among significant alleles; rest -> reference (tag kept)
import os,sys,importlib.util,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE);os.chdir(HERE)
import numpy as np,pandas as pd
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
A=pd.read_csv(h2.CA+"rule283_alleles_INTERNAL.csv");K=pd.read_csv(h2.CA+"run141_137k_all_calls_INTERNAL.csv")
NB=25;MINPK=3
def valley(x,gain):
    h,e=np.histogram(x,bins=NB,range=(0,1));s=np.convolve(np.pad(h.astype(float),1,mode="edge"),np.ones(3)/3,"valid");idx=range(NB-1,-1,-1) if gain else range(NB)
    pk=None
    for i in idx:
        l=s[i-1] if i>0 else -1;r=s[i+1] if i<NB-1 else -1
        if s[i]>=l and s[i]>=r and h[i]>=MINPK: pk=i;break
    if pk is None: return None,h
    step=-1 if gain else 1;i=pk
    while 0<=i+step<NB and s[i+step]>0.5*s[pk]: i+=step
    if not(0<=i+step<NB): return None,h
    t=i+step
    far=s[:t] if gain else s[t+1:]
    if far.size==0 or far.max()<MINPK: return None,h  # no second mode beyond the dip: graded, not two-state
    return float((e[t]+e[t+1])/2),h
out=[];rows=[]
for j in (1802,5395,4370,3083):
    a=A[A.idx==j].copy();uh,up,nm,cov=h2.matrix(j);f=np.where(cov>=h2.MINCOV,nm/np.maximum(cov,1),np.nan)
    kk=K[K.idx==j];kg=kk[kk.grp==int(kk.grp.mode()[0])];cf=np.array([((kg.start.values<=u)&(kg.end.values>=u)).mean() for u in up]);inw=np.where(cf>=0.5)[0]
    if len(inw)<5:
        w5=np.convolve(cf,np.ones(5),"valid");s0=int(np.argmax(w5));inw=np.arange(s0,s0+5)
    rm=pd.Series(np.nanmean(f[:,inw],1),index=uh);a["region_mean"]=rm.reindex(a.hapid).values
    sig=a.allele_class.str.startswith("outlier");dn="gain" if (a.allele_class=="outlier_gain").any() else "loss";gain=dn=="gain"
    x=a.loc[sig,"region_mean"].dropna().values;t,h=valley(x,gain)
    keep=sig&((a.region_mean>=t) if gain else (a.region_mean<=t)) if t is not None else (sig&False)  # no valley -> graded locus, no outliers
    a["scan_significant"]=sig;a["demoted"]=sig&~keep
    a["allele_class"]=np.where(keep,"outlier_"+dn,np.where(a.allele_class=="unassessed","unassessed","reference"))
    a["subthreshold"]=(a.subthreshold.astype(bool)|a.demoted)&(a.allele_class=="reference")
    out.append((j,dn,len(x),"none" if t is None else round(t,2),int(keep.sum()),int(a.demoted.sum()),h.tolist()));rows.append(a)
R=pd.concat(rows);R.to_csv(h2.CA+"rule284_alleles_INTERNAL.csv",index=False)
R["rule_class"]=R.allele_class.map(lambda x:"outlier" if x.startswith("outlier") else ("reference" if x=="reference" else None))
R[["idx","hapid","rule_class","subthreshold","allele_class"]].to_csv(h2.CA+"rule284_for_view_INTERNAL.csv",index=False)
print("locus dir n_sig valley_cut n_outlier n_demoted histogram(25 bins 0-1, significant alleles)")
for o in out:print(*o)
