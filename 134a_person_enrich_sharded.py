#!/usr/bin/env python3
# 134a: person-level length-permutation enrichment of methylation-first run calls (133d). Statistic: min over tail levels of hypergeometric p
# (person called vs top-tail TRGT long allele); null permutes long-allele lengths across persons within ancestry. Sharded.
import os,sys,importlib.util,numpy as np,pandas as pd
from scipy.stats import hypergeom
D=os.path.dirname(os.path.abspath(__file__))+'/'
sp=importlib.util.spec_from_file_location('m128',D+'128a_scan_null_check.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
SH=int(os.environ.get('SHARD','0'));NSH=int(os.environ.get('NSH','1'));B=int(os.environ.get('B','299'));TAG=os.environ.get('TAG','run133d_all')
Lg=np.load(D+'inputs/trgt_parsed/long_len_loci_major.npy',mmap_mode='r')
tp=[int(l.strip()) for l in open(D+'inputs/old_disk/trgt_parsed/persons.txt')];ti={p:i for i,p in enumerate(tp)}
trow=np.array([ti.get(int(p),-1) for p in m.pers])
QS=(0.90,0.95,0.99,0.999);MINM=(10,10,10,8)
c=pd.read_csv(D+'outputs/cpg_all/'+TAG+'_calls_INTERNAL.csv')
keys=sorted(c.groupby(['idx','grp']).groups.keys())[SH::NSH]
rng=np.random.RandomState(1000+SH);out=[]
cg=c.groupby(['idx','grp'])
for (j,gi) in keys:
    g=cg.get_group((j,gi))
    pr=np.where((m.pg==gi)&(trow>=0))[0]
    x=np.asarray(Lg[j][trow[pr]],float);v=np.isfinite(x)&(x>0);pr=pr[v];x=x[v];n=len(pr)
    if n<50: continue
    cp=set(g.person.tolist());k=np.array([p in cp for p in pr])
    if k.sum()<3: continue
    Kt=int(k.sum())
    def stat(xp):
        best=1.0
        for q,mn in zip(QS,MINM):
            t=xp>=np.quantile(xp,q);mm_=int(t.sum())
            if mm_<mn: continue
            best=min(best,hypergeom.sf(k[t].sum()-1,n,Kt,mm_))
        return best
    o=stat(x);ge=1
    for _ in range(B): ge+=stat(x[rng.permutation(n)])<=o
    out.append((int(j),int(gi),Kt,n,o,ge/(B+1),float(x.max())))
pd.DataFrame(out,columns=['idx','grp','ncalled','n','pobs','pperm','maxlen']).to_csv(D+'outputs/cpg_all/enrich134_s%d_INTERNAL.csv'%SH,index=False)
print('done',len(out),'units')
