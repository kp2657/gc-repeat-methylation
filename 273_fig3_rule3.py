# 273 Fig 3 allele classification rule (refines HMM feedback): 3-profile binomial likelihood per allele, same rule at every locus.
# profiles per locus: ref = per-CpG mean of non-called alleles that the seeded HMM leaves reference; out = per-CpG mean of called alleles with HMM support;
# mid = (ref+out)/2. Class = argmax of [log prior + sum_CpG binomial loglik]; priors = ref 1-eps, mid 1-> equal to out. Moves tagged vs seed.
import os,sys,importlib.util,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE);os.chdir(HERE)
import numpy as np,pandas as pd
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
A=pd.read_csv(h2.CA+os.environ.get("INF","hmm_seeded_fig3B_INTERNAL.csv"));K=pd.read_csv(h2.CA+"run141_137k_all_calls_INTERNAL.csv")
LOCI=[int(x) for x in os.environ.get("LOCI","1802,5395,4370,3083").split(",")];EPS=1e-3;rows=[];sm=[]
def ll(p,k,n):
    p=np.clip(p,EPS,1-EPS);return (k*np.log(p)+(n-k)*np.log(1-p)).sum(1)
for j in LOCI:
    a=A[A.idx==j].set_index("hapid");kk=K[K.idx==j];uh,up,nm,cov=h2.matrix(j)
    lo,hi=kk.start.min(),kk.end.max();inw=np.where((up>=lo)&(up<=hi))[0];aa,bb=max(inw.min()-5,0),min(inw.max()+6,len(up))
    n=np.where(cov[:,aa:bb]>=h2.MINCOV,cov[:,aa:bb],0).astype(float);k=np.where(n>0,nm[:,aa:bb],0).astype(float)
    frac=(n>0).mean(1);keep=frac>=0.3;uh2=uh[keep];n=n[keep];k=k[keep]
    m=a.reindex(uh2);seed=m.seed.values==1;hm=m.hmm.values==1;ref=~seed&~hm;ou=seed&hm
    f=np.where(n>0,k/np.maximum(n,1),np.nan);pr=np.nanmean(f[ref],0);po=np.nanmean(f[ou],0);pr=np.nan_to_num(pr,nan=0.0);po=np.nan_to_num(po,nan=0.0);pm=(pr+po)/2
    L=np.stack([ll(pr[None,:],k,n),ll(pm[None,:],k,n),ll(po[None,:],k,n)],1)
    cl=L.argmax(1);cn=np.array(["reference","partial","outlier"])[cl]
    seedc=np.where(seed,"called",np.where(hm,"promo","ref"))
    for s in ("ref","promo","called"):
        mk=seedc==s;sm.append((j,s,int(mk.sum()),int((cn[mk]=="reference").sum()),int((cn[mk]=="partial").sum()),int((cn[mk]=="outlier").sum())))
    rows.append(pd.DataFrame({"idx":j,"hapid":uh2,"seed_class":seedc,"rule_class":cn,"llr_out_vs_ref":L[:,2]-L[:,0]}))
pd.concat(rows).to_csv(h2.CA+"rule3_alleles_INTERNAL.csv",index=False)
print(pd.DataFrame(sm,columns=["idx","seed_class","n","->reference","->partial","->outlier"]).to_string())
