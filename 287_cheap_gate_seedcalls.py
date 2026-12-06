# 287 cheap locus gate: valley test with second-mode rule on mean methylation (meanf) of seed-called alleles, all loci
import os,sys,importlib.util,warnings,pandas as pd,numpy as np
warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(HERE);sys.path.insert(0,HERE)
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
NB=25;MINPK=3;MINN=30
def valley(x,gain):
    h,e=np.histogram(x,bins=NB,range=(0,1));s=np.convolve(np.pad(h.astype(float),1,mode="edge"),np.ones(3)/3,"valid");idx=range(NB-1,-1,-1) if gain else range(NB)
    pk=None
    for i in idx:
        l=s[i-1] if i>0 else -1;r=s[i+1] if i<NB-1 else -1
        if s[i]>=l and s[i]>=r and h[i]>=MINPK: pk=i;break
    if pk is None: return None
    step=-1 if gain else 1;i=pk
    while 0<=i+step<NB and s[i+step]>0.5*s[pk]: i+=step
    if not(0<=i+step<NB): return None
    t=i+step;far=s[:t] if gain else s[t+1:]
    if far.size==0 or far.max()<2: return None
    # valley depth: deepest smoothed point between the outlier-side peak and the far-side peak must be <=0.5x the lower of the two peaks
    fp=int(np.argmax(far)) if gain else t+1+int(np.argmax(far))
    lo,hi=(fp,pk) if gain else (pk,fp)
    vmin=s[lo:hi+1].min()
    if vmin>0.5*min(s[pk],s[fp]): return None
    return float((e[t]+e[t+1])/2)
K=pd.read_csv(h2.CA+"run141_137k_all_calls_INTERNAL.csv")
K["h"]=K.person.astype(str)+"_"+K.hap.astype(str)
print("dir values:",K.dir.unique()[:6],flush=True)
rows=[]
for j,g in K.groupby("idx"):
    g=g[g.grp==int(g.grp.mode()[0])]  # modal call group only (the window being classified)
    a=g.groupby("h").agg(m=("meanf","mean"),d=("dir","first"));n=len(a)
    gain=(a.d.astype(str).str.lower().str.startswith("g")|(a.d.astype(str)=="1")|(a.d.astype(str)=="+1")).mean()>=0.5
    t=valley(a.m.values,gain) if n>=MINN else None
    rows.append((j,n,"gain" if gain else "loss",t,"too_few" if n<MINN else ("two_state" if t is not None else "graded")))
R=pd.DataFrame(rows,columns=["idx","n_called","dir","cut","verdict"]);R.to_csv("outputs/cpg_all/cheap_gate_INTERNAL.csv",index=False)
print(R.verdict.value_counts());print(R[R.idx.isin([1802,5395,4370,3083])])
