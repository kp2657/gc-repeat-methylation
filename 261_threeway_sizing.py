
import os,sys,importlib.util
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
sys.path.insert(0,HERE)
from config import IN,OUT
import warnings;warnings.filterwarnings("ignore")
import numpy as np,pandas as pd
CA=OUT+"cpg_all/"
sp=importlib.util.spec_from_file_location("m136",HERE+"153a_allele_effect141_mod.py");b=importlib.util.module_from_spec(sp);sp.loader.exec_module(b);m=b.m
K=pd.read_csv(CA+"run141_137k_all_calls_INTERNAL.csv")
en=pd.read_csv(CA+"enrich141nd5k_all_INTERNAL.csv")
hits=set(en[en.bh<0.05].idx.astype(int))
rng=np.random.RandomState(1)
tested=sorted(en.idx.astype(int))
ids=sorted(hits|set(rng.choice(tested,200,replace=False)))
def matrix(j):
    parts=[m.mm[f][m.ST[f,j]:m.EN[f,j]] for f in range(len(m.mm)) if m.EN[f,j]>m.ST[f,j]]
    a=np.concatenate(parts);a=a[(a["h"]==1)|(a["h"]==2)]
    hid=a["p"].astype(np.int64)*2+(a["h"]-1);uh,hi=np.unique(hid,return_inverse=True);up,ci=np.unique(a["pos"],return_inverse=True)
    cov=np.zeros((len(uh),len(up)),np.float32);nm=np.zeros_like(cov)
    cov[hi,ci]=a["cov"];nm[hi,ci]=a["nm"]
    f=np.where(cov>=5,nm/np.maximum(cov,1),np.nan)
    ixs=np.array(sorted(set(b.build_XY(j)[0].tolist())))
    keep=np.isin(uh//2,ixs)
    return uh[keep],up,f[keep],cov[keep]
def maxrun(x):
    best=0;c=0
    for v in x:
        c=c+1 if v else 0
        best=max(best,c)
    return best
rows=[]
for j in ids:
    d=dict(idx=j,hit=int(j in hits))
    try:
        kk=K[K.idx==j]
        uh,up,f,cov=matrix(j)
        med=np.nanmedian(f,0)
        dev=f-med
        called=set((kk.person.astype(np.int64)*2+(kk.hap.astype(np.int64)-1)).tolist())
        isc=np.array([h in called for h in uh])
        ref=np.zeros(len(uh),bool)
        for i in range(len(uh)):
            r=max(maxrun(dev[i]>=0.2),maxrun(dev[i]<=-0.2))
            ref[i]=(r<3)
        ind=~isc&~ref
        d.update(nhap=len(uh),ncalled=int(isc.sum()),called_but_noshift=int((isc&ref).sum()),nref=int((ref&~isc).sum()),nind=int(ind.sum()))
    except Exception as e:
        d["err"]=str(e)[:80]
    rows.append(d);pd.DataFrame(rows).to_csv(CA+"threeway_size_INTERNAL.csv",index=False)
print("DONE",len(rows))
