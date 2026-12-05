#!/usr/bin/env python3
# 134b: pooled locus-level person enrichment of methylation-run calls vs TRGT long-allele length.
# person called = any haplotype with a run call (any ancestry); stratified permutation: long-allele lengths permuted among persons within ancestry stratum.
# statistic = min over tail levels (0.90,0.95,0.99,0.999) of hypergeometric sf for #called in top tail. Tail sets are fixed under the stratified permutation (pooled multiset unchanged),
# so the sf is tabulated per level. Sequential Besag-Clifford stop: stop at H exceedances, else at BMAX.
import os,importlib.util,numpy as np,pandas as pd
from scipy.stats import hypergeom
D=os.path.dirname(os.path.abspath(__file__))+'/'
sp=importlib.util.spec_from_file_location('m128',D+'128a_scan_null_check.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
SH=int(os.environ.get('SHARD','0'));NSH=int(os.environ.get('NSH','1'));H=int(os.environ.get('H','25'));BMAX=int(os.environ.get('BMAX','50000'))
TAG=os.environ.get('TAG','run133d_all');OUTN=os.environ.get('OUTN','enrich134b')
Lg=np.load(D+'inputs/trgt_parsed/long_len_loci_major.npy',mmap_mode='r')
tp=[int(l.strip()) for l in open(D+'inputs/old_disk/trgt_parsed/persons.txt')];ti={p:i for i,p in enumerate(tp)}
trow=np.array([ti.get(int(p),-1) for p in m.pers])
QS=(0.90,0.95,0.99,0.999);MINM=(10,10,10,8)
c=pd.read_csv(D+'outputs/cpg_all/'+TAG+'_calls_INTERNAL.csv')
cp=c.groupby('idx').person.apply(lambda s:np.unique(s.values))
loci=sorted(cp.index[[len(v)>=3 for v in cp.values]])
if os.environ.get('LOCI'): loci=[int(v) for v in os.environ['LOCI'].split(',')]
loci=loci[SH::NSH]
rng=np.random.RandomState(7000+SH);out=[]
for j in loci:
    pr=np.where((m.pg>=0)&(trow>=0))[0]
    x=np.asarray(Lg[j][trow[pr]],float);v=np.isfinite(x)&(x>0);pr=pr[v];x=x[v];n=len(pr)
    if n<50: continue
    st=m.pg[pr]
    cps=set(cp[j].tolist());k=np.array([p in cps for p in pr]);K=int(k.sum())
    if K<3: continue
    levels=[]
    for q,mn in zip(QS,MINM):
        t=np.quantile(x,q);mm_=int((x>=t).sum())
        if mm_<mn: continue
        kk=np.arange(0,min(K,mm_)+1);tab=hypergeom.sf(kk-1,n,K,mm_)
        levels.append((t,tab))
    if not levels: continue
    def stat(xp):
        kx=xp[k];return min(tab[min(int((kx>=t).sum()),len(tab)-1)] for t,tab in levels)
    o=stat(x);idx_by=[np.where(st==g)[0] for g in np.unique(st)]
    ge=0;b=0
    while b<BMAX and ge<H:
        xp=x.copy()
        for ii in idx_by: xp[ii]=x[ii][rng.permutation(len(ii))]
        ge+=stat(xp)<=o;b+=1
    out.append((int(j),K,n,o,(ge+1)/(b+1),b,float(x.max()),len(idx_by)))
pd.DataFrame(out,columns=['idx','ncalled','n','pobs','pperm','B','maxlen','nstrata']).to_csv(D+'outputs/cpg_all/'+OUTN+'_s%d_INTERNAL.csv'%SH,index=False)
print('done',len(out),'loci')
