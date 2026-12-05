#!/usr/bin/env python3
# 130a: length-dependence test of tail methylation. Per locus: haplotype score = region methylation (sum nm / sum cov over CpGs with cov>=3; need >=15 reads).
# Tail indicator at ancestry-quantile q in (0.90,0.95,0.99). Statistic T = min over length cuts m (top-m longest haplotypes) and q of the one-sided hypergeometric p of tail excess among the top-m.
# Null: permute whole persons' length pairs among persons within ancestry (keeps hap1/hap2 length pairing and per-person score structure); T recomputed each time so the scan is paid for. Adaptive B.
import os,sys,importlib.util,time,numpy as np,pandas as pd
from multiprocessing import Pool
from scipy.stats import hypergeom
D=os.path.dirname(os.path.abspath(__file__))+'/'; O=D+'inputs/old_disk/cohort_v2/'
sp=importlib.util.spec_from_file_location('m128',D+'128a_scan_null_check.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
L1=np.load(O+'arrays_hp_len/l1.npy'); L2=np.load(O+'arrays_hp_len/l2.npy')
spers=[l.strip() for l in open(O+'arrays/persons.txt')]; si={p:i for i,p in enumerate(spers)}
prow=np.array([si.get(str(p),-1) for p in m.pers])
STEP=int(os.environ.get('STEP','100')); B0=int(os.environ.get('B0','199')); B1=int(os.environ.get('B1','2999'))
QS=np.array([0.90,0.95,0.99]); MINL=10
loci=pd.read_csv(D+'outputs/fig1/outlier_calls_v4.csv').idx.values.astype(int)[::STEP]
def tstat(E,order,mm,N,K):
    X=np.cumsum(E[:,order],1)[:,mm-1]
    p=hypergeom.sf(X-1,N,K[:,None],mm[None,:]); return p,X
def one(j):
    parts=[m.mm[f][m.ST[f,j]:m.EN[f,j]] for f in range(len(m.mm)) if m.EN[f,j]>m.ST[f,j]]
    if not parts: return None
    a=np.concatenate(parts); a=a[((a['h']==1)|(a['h']==2))&(a['cov']>=3)]
    if len(a)==0: return None
    hid=a['p'].astype(np.int64)*2+(a['h'].astype(np.int64)-1); uh,hi=np.unique(hid,return_inverse=True)
    cov=np.bincount(hi,weights=a['cov'].astype(float)); nm=np.bincount(hi,weights=a['nm'].astype(float))
    score=np.where(cov>=15,nm/np.maximum(cov,1),np.nan)
    pidx=uh//2; hh=uh%2; up,pi=np.unique(pidx,return_inverse=True)
    S=np.full((len(up),2),np.nan); S[pi,hh]=score
    rows=prow[up]; v=rows>=0; Lm=np.full((len(up),2),np.nan)
    Lm[v,0]=L1[rows[v],j]; Lm[v,1]=L2[rows[v],j]; Lm[Lm<=0]=np.nan
    both=np.isfinite(S).all(1)&np.isfinite(Lm).all(1); up=up[both]; S=S[both]; Lm=Lm[both]
    g=m.pg[up]; grp=[np.where(g==gi)[0] for gi in range(5)]; grp=[x for x in grp if len(x)>=25]
    if not grp: return None
    Sg=[S[x] for x in grp]; Lg=[Lm[x] for x in grp]
    E=np.concatenate([np.stack([(s>np.quantile(s,q)).ravel() for q in QS]) for s in Sg],1).astype(np.int8)
    N=E.shape[1]
    if N<100: return None
    K=E.sum(1).astype(int)
    Lflat=np.concatenate([l.ravel() for l in Lg]); Ls=np.sort(Lflat)[::-1]
    valid=np.where(Ls[:-1]>Ls[1:])[0]+1
    cand=np.unique(np.round(np.geomspace(MINL,max(N//2,MINL+1),14)).astype(int))
    valid=valid[(valid>=MINL)&(valid<=N//2)]
    if len(valid)==0: return None
    mm=np.unique(valid[np.clip(np.searchsorted(valid,cand),0,len(valid)-1)])
    order=np.argsort(-Lflat,kind='stable'); p,X=tstat(E,order,mm,N,K); T=p.min(); qi,mi=np.unravel_index(p.argmin(),p.shape)
    rng=np.random.RandomState(int(j)+13); cnt=0; B=0
    def perm_once():
        Lp=np.concatenate([l[rng.permutation(len(l))].ravel() for l in Lg]); o=np.argsort(-Lp,kind='stable')
        return tstat(E,o,mm,N,K)[0].min()
    for B in range(1,B0+1): cnt+= perm_once()<=T
    if (1+cnt)/(B0+1)<=0.05:
        for B in range(B0+1,B1+1): cnt+= perm_once()<=T
    mb=int(mm[mi]); xb=int(X[qi,mi])
    return (int(j),N,len(grp),float(np.median(np.concatenate([s.ravel() for s in Sg]))),mb,float(Ls[mb-1]),float(QS[qi]),xb,int(K[qi]),xb/mb,(K[qi]-xb)/max(N-mb,1),float(T),(1+cnt)/(B+1),B)
if __name__=='__main__':
    cols=['idx','N','ngrp','med','m','Lstar','q','X','K','rate_long','rate_short','T','p','B']; rows=[]; t0=time.time()
    with Pool(16) as P:
        for k,o in enumerate(P.imap_unordered(one,loci)):
            if o is not None: rows.append(o)
            if k%20==0: print(k,len(loci),len(rows),round(time.time()-t0),flush=True)
    pd.DataFrame(rows,columns=cols).to_csv(D+'outputs/cpg_all/'+os.environ.get('OUTN','lenscan_INTERNAL.csv'),index=False); print('DONE130a',len(rows),round(time.time()-t0),flush=True)
