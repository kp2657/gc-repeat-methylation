#!/usr/bin/env python3
# 136a: allele-level length enrichment of kept methylation-outlier calls. Unit = haplotype (allele) with its own TRGT length and its own kept call (run135k).
# Allele lengths per person: homozygous (gap<=3 motif units) -> both = long; heterozygous -> TRGT long length goes to the haplotype with longer read-based length (l1 vs l2), short to the other; equal read length -> person dropped.
# Statistic: min over tail levels of hypergeometric sf for called alleles in the top-q tail of pooled allele lengths. Null: permute persons' (len1,len2) pairs within ancestry strata (calls fixed). Sequential Besag-Clifford stop.
import os,importlib.util,numpy as np,pandas as pd
from scipy.stats import hypergeom
D=os.path.dirname(os.path.abspath(__file__))+'/';IN=D+'inputs/'
sp=importlib.util.spec_from_file_location('m128',D+'128a_scan_null_check_local.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
SH=int(os.environ.get('SHARD','0'));NSH=int(os.environ.get('NSH','1'));H=int(os.environ.get('H','25'));BMAX=int(os.environ.get('BMAX','50000'))
TAG=os.environ.get('TAG','run135k_all');OUTN=os.environ.get('OUTN','enrich136')
OD=IN+'old_disk/';d=OD+'trgt_parsed/';A=OD+'cohort_v2/arrays/'
pers=[l.strip() for l in open(d+'persons.txt')];spers=[l.strip() for l in open(A+'persons.txt')];si={p:i for i,p in enumerate(spers)};sel=np.array([si[p] for p in pers])
assert len(pers)==len(m.pers) and all(int(a)==int(b) for a,b in zip(pers[:50],m.pers[:50]))
L1=np.load(OD+'cohort_v2/arrays_hp_len/l1.npy',mmap_mode='r');L2=np.load(OD+'cohort_v2/arrays_hp_len/l2.npy',mmap_mode='r')
Lg=np.load(IN+'trgt_parsed/long_len_loci_major.npy',mmap_mode='r');Sh=np.load(IN+'trgt_parsed/short_len_loci_major.npy',mmap_mode='r')
bed=[l.rstrip().split(chr(9)) for l in open(IN+'trgt_v2/adv12034.trgt.bed')];mlen=np.array([len(b[3].split('MOTIFS=')[1].split(';')[0].split(',')[0]) for b in bed])
QS=(0.90,0.95,0.99,0.999);MINM=(10,10,10,8)
c=pd.read_csv(D+'outputs/cpg_all/'+TAG+'_calls_INTERNAL.csv');cp=c.groupby('idx').person.nunique();loci=sorted(cp.index[cp>=3])
if os.environ.get('LOCI'): loci=[int(v) for v in os.environ['LOCI'].split(',')]
loci=loci[SH::NSH];rng=np.random.RandomState(8000+SH);out=[]
COLS=['idx','ncalled_persons','ncalled_alleles','npersons','n_het_dropped','pobs','pperm','B','nstrata','ndropped'];fn=D+'outputs/cpg_all/%s_s%d_INTERNAL.csv'%(OUTN,SH)
if os.path.exists(fn):
    _p=pd.read_csv(fn);out=[tuple(r) for r in _p.itertuples(index=False)];_d=set(_p.idx.astype(int));loci=[l for l in loci if l not in _d]
cg=c[['idx','person','hap']].drop_duplicates();g=dict(list(cg.groupby('idx')))
ALL=pd.read_csv(D+'outputs/cpg_all/run133d_all_calls_INTERNAL.csv',usecols=['idx','person','hap']).drop_duplicates();ga=dict(list(ALL.groupby('idx')))
for _j in loci:
    if _j not in ga: ga[_j]=ALL.iloc[:0]
for j in loci:
    lo=np.asarray(Lg[j],float);sh=np.asarray(Sh[j],float);r1=np.asarray(L1[:,j],float)[sel];r2=np.asarray(L2[:,j],float)[sel]
    base=np.isfinite(lo)&np.isfinite(sh)&np.isfinite(r1)&np.isfinite(r2)&(lo>0)&(m.pg>=0);gap=(lo-sh)>3*mlen[j]
    drop=int((base&gap&(r1==r2)).sum());ok=base&(~gap|(r1!=r2));ix=np.where(ok)[0];n=len(ix)
    if n<50: continue
    X=np.where(gap[ix][:,None],np.where((r1[ix]>r2[ix])[:,None],np.stack([lo[ix],sh[ix]],1),np.stack([sh[ix],lo[ix]],1)),np.stack([lo[ix],lo[ix]],1))
    Y=np.zeros((n,2),bool);pos={p:i for i,p in enumerate(ix)};gj=g[j]
    for p,h in zip(gj.person.values,gj.hap.values):
        k=pos.get(int(p))
        if k is not None and h in (1,2): Y[k,int(h)-1]=True
    K=int(Y.sum());kp=int(Y.any(1).sum())
    if kp<3: continue
    Z=np.zeros((n,2),bool)
    for p,h in zip(ga[j].person.values,ga[j].hap.values):
        k=pos.get(int(p))
        if k is not None and h in (1,2) and not Y[k,int(h)-1]: Z[k,int(h)-1]=True
    nz=int(Z.sum());x=X[~Z];N=len(x);levels=[]
    for q,mn in zip(QS,MINM):
        t=np.quantile(x,q);mm_=int((x>=t).sum())
        if mm_<mn: continue
        levels.append(t)
    if not levels: continue
    cache={}
    def hs(k,mm):
        key=(k,mm)
        if key not in cache: cache[key]=hypergeom.sf(k-1,N,K,mm)
        return cache[key]
    nY=~Z
    def stat(Xp): return min(hs(int(((Xp>=t)&Y).sum()),int(((Xp>=t)&nY).sum())) for t in levels)
    o=stat(X);st=m.pg[ix];idx_by=[np.where(st==s)[0] for s in np.unique(st)];ge=0;b=0
    while b<BMAX and ge<H:
        Xp=X.copy()
        for ii in idx_by: Xp[ii]=X[ii][rng.permutation(len(ii))]
        ge+=stat(Xp)<=o;b+=1
    out.append((int(j),kp,K,n,drop,o,(ge+1)/(b+1),b,len(idx_by),nz))
    if len(out)%25==0: pd.DataFrame(out,columns=COLS).to_csv(fn,index=False)
pd.DataFrame(out,columns=['idx','ncalled_persons','ncalled_alleles','npersons','n_het_dropped','pobs','pperm','B','nstrata','ndropped']).to_csv(D+'outputs/cpg_all/%s_s%d_INTERNAL.csv'%(OUTN,SH),index=False)
print('done',SH,len(out))
