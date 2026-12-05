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
cg=c[['idx','person','hap']].drop_duplicates();g=dict(list(cg.groupby('idx')))

from config import THRESH
cd=c[['idx','person','hap','dir']].drop_duplicates(); gdn=dict(list(cd[cd.dir=="loss"].groupby("idx"))); gup=dict(list(cd[cd.dir=="gain"].groupby("idx")))
ALL=pd.read_csv(D+'outputs/cpg_all/run133d_all_calls_INTERNAL.csv',usecols=['idx','person','hap']).drop_duplicates();gal=dict(list(ALL.groupby('idx')))
rows=[]
for j in loci:
    lo=np.asarray(Lg[j],float);sh=np.asarray(Sh[j],float);r1=np.asarray(L1[:,j],float)[sel];r2=np.asarray(L2[:,j],float)[sel]
    base=np.isfinite(lo)&np.isfinite(sh)&np.isfinite(r1)&np.isfinite(r2)&(lo>0)&(m.pg>=0);gap=(lo-sh)>3*mlen[j]
    ok=base&(~gap|(r1!=r2));ix=np.where(ok)[0];n=len(ix)
    if n<50: continue
    X=np.where(gap[ix][:,None],np.where((r1[ix]>r2[ix])[:,None],np.stack([lo[ix],sh[ix]],1),np.stack([sh[ix],lo[ix]],1)),np.stack([lo[ix],lo[ix]],1))
    pos={p:i for i,p in enumerate(ix)}
    def Ym(gd):
        Y=np.zeros((n,2),bool)
        if j in gd:
            for p,h in zip(gd[j].person.values,gd[j].hap.values):
                kk=pos.get(int(p))
                if kk is not None and h in (1,2): Y[kk,int(h)-1]=True
        return Y
    Yu=Ym(gup);Yd=Ym(gdn);Ya=Yu|Yd
    Z=Ym(gal)&~Ya
    pool=np.concatenate([np.asarray(Lg[j],float),np.asarray(Sh[j],float)]);pool=pool[np.isfinite(pool)&(pool>0)]
    if len(pool)<1000: continue
    p90=np.percentile(pool,90);med=np.median(pool);q1,q3=np.percentile(pool,[25,75]);sc=max(q3-q1,mlen[j])
    u=np.unique(pool[pool>med]);gp=0.0;bound=np.inf
    if len(u)>=2:
        gg=np.diff(np.concatenate([[med],u]));kk=int(np.argmax(gg));gp=gg[kk]/sc;bound=u[kk]
    gr=gp>=THRESH;thr=THRESH*p90
    LO=(X>=thr)|(gr&(X>=bound))
    r=dict(idx=j,nall=2*n,nlo=int(LO.sum()))
    for nm,Y in (('any',Ya),('up',Yu),('dn',Yd)):
        r[nm+'_a']=int((Y&LO).sum());r[nm+'_b']=int((Y&~LO).sum());r[nm+'_c']=int((~Y&LO&~Z).sum());r[nm+'_d']=int((~Y&~LO&~Z).sum())
    for nm,Y in (('any',Ya),('up',Yu),('dn',Yd)):
        disc=(LO[:,0]^LO[:,1])&(Y[:,0]^Y[:,1])&~(Z[:,0]|Z[:,1]);hit=disc&((Y[:,0]&LO[:,0])|(Y[:,1]&LO[:,1]))
        r[nm+'_pairs']=int(disc.sum());r[nm+'_pairs_lo']=int(hit.sum())
    rows.append(r)
    if len(rows)%200==0: print(len(rows),flush=True)
pd.DataFrame(rows).to_csv(D+'outputs/cpg_all/hapdisc141nd_s'+str(SH)+'_INTERNAL.csv',index=False);print('done',len(rows),flush=True)
