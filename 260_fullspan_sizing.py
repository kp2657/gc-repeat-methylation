
import os,sys,importlib.util,glob,time
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
sys.path.insert(0,HERE)
from config import IN,OUT
import numpy as np,pandas as pd
CA=OUT+"cpg_all/"
SH=int(os.environ.get("MYSHARD","0"));NS=int(os.environ.get("MYNSH","1"));SAMPLE=os.environ.get("SAMPLE","1")
sp=importlib.util.spec_from_file_location("m136",HERE+"153a_allele_effect141_mod.py");b=importlib.util.module_from_spec(sp);sp.loader.exec_module(b);m=b.m
K=pd.read_csv(CA+"run141_137k_all_calls_INTERNAL.csv")
en=pd.read_csv(CA+"enrich141nd5k_all_INTERNAL.csv")
hits=set(en[en.bh<0.05].idx.astype(int)) if "bh" in en.columns else set()
rng=np.random.RandomState(1)
tested=sorted(en.idx.astype(int))
ids=sorted(hits|set(rng.choice(tested,200,replace=False))) if SAMPLE=="1" else tested
ids=ids[SH::NS]
def matrix(j):
    parts=[m.mm[f][m.ST[f,j]:m.EN[f,j]] for f in range(len(m.mm)) if m.EN[f,j]>m.ST[f,j]]
    a=np.concatenate(parts);a=a[(a["h"]==1)|(a["h"]==2)]
    hid=a["p"].astype(np.int64)*2+(a["h"]-1);uh,hi=np.unique(hid,return_inverse=True);up,ci=np.unique(a["pos"],return_inverse=True)
    cov=np.zeros((len(uh),len(up)),np.float32);cov[hi,ci]=a["cov"]
    return uh,up,cov
rows=[]
for j in ids:
    try:
        kk=K[K.idx==j]
        d=dict(idx=j,hit=int(j in hits),ncalls=len(kk))
        uh,up,cov=matrix(j)
        if len(kk)==0: rows.append(d);continue
        lo=np.median(kk.start);hi=np.median(kk.end)
        cols=(up>=lo)&(up<=hi);nc=int(cols.sum())
        full=(cov[:,cols]>=5).all(1) if nc>0 else np.zeros(len(uh),bool)
        hid_call=set((kk.person.astype(np.int64)*2+(kk.hap.astype(np.int64)-1)).tolist())
        isc=np.array([h in hid_call for h in uh])
        d.update(nhap=len(uh),ncpg_win=nc,nfull=int(full.sum()),ncalled=int(isc.sum()),ncalled_full=int((isc&full).sum()),nref_full=int((~isc&full).sum()))
    except Exception as e:
        d=dict(idx=j,err=str(e)[:80])
    rows.append(d);pd.DataFrame(rows).to_csv(CA+"fullspan_size_s%d_INTERNAL.csv"%SH,index=False)
print("DONE",len(rows))
