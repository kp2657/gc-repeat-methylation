# module copy of 136b_allele_effect_local pointing at extended calls (141)
#!/usr/bin/env python3
# 136b: allele-level effect size (log2 enrichment of called alleles in the best length tail) + helper build_XY(j) used for Fig 3 examples. No permutations.
import os,importlib.util,numpy as np,pandas as pd
from scipy.stats import hypergeom
D=os.path.dirname(os.path.abspath(__file__))+'/';IN=D+'inputs/';OD=IN+'old_disk/';d=OD+'trgt_parsed/';A=OD+'cohort_v2/arrays/'
sp=importlib.util.spec_from_file_location('m128',D+'128a_scan_null_check_local.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
pers=[l.strip() for l in open(d+'persons.txt')];spers=[l.strip() for l in open(A+'persons.txt')];si={p:i for i,p in enumerate(spers)};sel=np.array([si[p] for p in pers])
L1=np.load(OD+'cohort_v2/arrays_hp_len/l1.npy',mmap_mode='r');L2=np.load(OD+'cohort_v2/arrays_hp_len/l2.npy',mmap_mode='r')
Lg=np.load(IN+'trgt_parsed/long_len_loci_major.npy',mmap_mode='r');Sh=np.load(IN+'trgt_parsed/short_len_loci_major.npy',mmap_mode='r')
bed=[l.rstrip().split(chr(9)) for l in open(IN+'trgt_v2/adv12034.trgt.bed')];mlen=np.array([len(b[3].split('MOTIFS=')[1].split(';')[0].split(',')[0]) for b in bed])
QS=(0.90,0.95,0.99,0.999);MINM=(10,10,10,8)
c=pd.read_csv(D+'outputs/cpg_all/run141_137k_all_calls_INTERNAL.csv');g=dict(list(c[['idx','person','hap']].drop_duplicates().groupby('idx')))
def build_XY(j):
    lo=np.asarray(Lg[j],float);sh=np.asarray(Sh[j],float);r1=np.asarray(L1[:,j],float)[sel];r2=np.asarray(L2[:,j],float)[sel]
    base=np.isfinite(lo)&np.isfinite(sh)&np.isfinite(r1)&np.isfinite(r2)&(lo>0)&(m.pg>=0);gap=(lo-sh)>3*mlen[j]
    ok=base&(~gap|(r1!=r2));ix=np.where(ok)[0];n=len(ix)
    X=np.where(gap[ix][:,None],np.where((r1[ix]>r2[ix])[:,None],np.stack([lo[ix],sh[ix]],1),np.stack([sh[ix],lo[ix]],1)),np.stack([lo[ix],lo[ix]],1))
    Y=np.zeros((n,2),bool);pos={p:i for i,p in enumerate(ix)};gj=g[j]
    for p,h in zip(gj.person.values,gj.hap.values):
        k=pos.get(int(p))
        if k is not None and h in (1,2): Y[k,int(h)-1]=True
    return ix,X,Y
if __name__=='__main__':
    SH=int(os.environ.get('SHARD','0'));NSH=int(os.environ.get('NSH','1'));E=pd.read_csv(D+'outputs/cpg_all/enrich141_all_INTERNAL.csv');loci=sorted(E.idx)[SH::NSH];out=[]
    for j in loci:
        ix,X,Y=build_XY(j);x=X.ravel();N=len(x);K=int(Y.sum());best=(2.0,0.0,0.0,0,0)
        for q,mn in zip(QS,MINM):
            t=np.quantile(x,q);top=(X>=t);mm_=int(top.sum())
            if mm_<mn or mm_>0.25*N: continue
            k=int((top&Y).sum());p=hypergeom.sf(k-1,N,K,mm_)
            if p<best[0]: best=(p,np.log2((k+0.5)/(K*mm_/N+0.5)),q,mm_,k)
        out.append((j,)+best+(K,N))
    pd.DataFrame(out,columns=['idx','psf','lfc','q','ntop','ktop','K','N']).to_csv(D+'outputs/cpg_all/effect136_s%d_INTERNAL.csv'%SH,index=False);print('done',SH)
