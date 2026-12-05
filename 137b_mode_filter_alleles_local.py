#!/usr/bin/env python3
# 137a: mode-based per-call filter on ALLELES. Reference = alleles (haplotypes of persons with usable TRGT length, same ancestry group, covering >=60% of the call CpGs).
# Modes of reference run-means from a KDE (bw 0.1); a call is kept if its run mean lies in a mode holding <=FMAX of reference alleles, or outside all modes. Needs >=20 reference alleles.
import os,sys,importlib.util,numpy as np,pandas as pd
D=os.path.dirname(os.path.abspath(__file__))+'/'
sp=importlib.util.spec_from_file_location('m136',D+'136b_allele_effect_local.py');b=importlib.util.module_from_spec(sp);sys.argv=[sys.argv[0]];sp.loader.exec_module(b);m=b.m
import collections,time
b.L1=np.asfortranarray(np.asarray(b.L1));b.L2=np.asfortranarray(np.asarray(b.L2));b.Lg=np.ascontiguousarray(np.asarray(b.Lg));b.Sh=np.ascontiguousarray(np.asarray(b.Sh))
gg=collections.defaultdict(lambda:pd.DataFrame({'person':[],'hap':[]}));gg.update(b.g);b.g=gg;T0=time.time()
SH=int(os.environ.get('SHARD','0'));NSH=int(os.environ.get('NSH','1'));TAG=os.environ.get('TAG','run133d_all');OUTN=os.environ.get('OUTN','run137')
c=pd.read_csv(D+'outputs/cpg_all/'+TAG+'_calls_INTERNAL.csv');loci=sorted(c.idx.unique())[SH::NSH]
if os.environ.get('LOCI'): loci=[int(x) for x in os.environ['LOCI'].split(',')]
FM=(0.01,0.025,0.05);GRID=np.linspace(-0.2,1.2,281);BW=0.1;MINREF=20
def modes(rw):
    d=np.exp(-0.5*((GRID[:,None]-rw[None,:])/BW)**2).sum(1)
    pk=[i for i in range(1,len(GRID)-1) if d[i]>=d[i-1] and d[i]>d[i+1] and d[i]>=0.05*d.max()]
    if not pk: return np.array([]),np.array([])
    cuts=[GRID[a+int(np.argmin(d[a:bb+1]))] for a,bb in zip(pk[:-1],pk[1:])]
    lo_,hi_=[],[]
    for n_,p in enumerate(pk):
        l=GRID[0] if n_==0 else cuts[n_-1];h=GRID[-1] if n_==len(pk)-1 else cuts[n_]
        i=p
        while i>0 and GRID[i]>l and d[i]>=0.1*d[p]: i-=1
        j=p
        while j<len(GRID)-1 and GRID[j]<h and d[j]>=0.1*d[p]: j+=1
        lo_.append(GRID[i]);hi_.append(GRID[j])
    return np.array(lo_),np.array(hi_)
out=[]
for jj,j in enumerate(loci):
    if jj%25==0: print('prog',SH,jj,len(loci),round(time.time()-T0),flush=True)
    cj=c[c.idx==j]
    try: ixs=set(b.build_XY(j)[0].tolist())
    except Exception as e: print('ERR',j,repr(e),flush=True);continue
    parts=[m.mm[f][m.ST[f,j]:m.EN[f,j]] for f in range(len(m.mm)) if m.EN[f,j]>m.ST[f,j]]
    if not parts: continue
    a=np.concatenate(parts);a=a[(a['h']==1)|(a['h']==2)]
    hid=a['p'].astype(np.int64)*2+(a['h']-1);uh,hi=np.unique(hid,return_inverse=True);up,ci=np.unique(a['pos'],return_inverse=True)
    cov=np.zeros((len(uh),len(up)),np.float32);nm=np.zeros_like(cov);cov[hi,ci]=a['cov'];nm[hi,ci]=a['nm']
    f=np.where(cov>=5,nm/np.maximum(cov,1),np.nan);hg=m.pg[(uh//2).astype(int)];pos={h:i for i,h in enumerate(uh)}
    isal=np.array([(int(h)//2) in ixs for h in uh]);cache={}
    for r in cj.itertuples():
        q=pos.get(int(r.person)*2+int(r.hap)-1)
        if q is None: continue
        w=(up>=r.start)&(up<=r.end)
        if w.sum()<1: continue
        key=(int(r.grp),int(r.start),int(r.end))
        if key not in cache:
            cv=np.isfinite(f[:,w]).sum(1)>=max(3,int(0.6*w.sum()));sel=(hg==r.grp)&cv&isal
            rw=np.nanmean(f[sel][:,w],axis=1);rw=rw[np.isfinite(rw)]
            if len(rw)<MINREF: cache[key]=None
            else: lo_,hi_=modes(rw);cache[key]=(rw,np.array(lo_),np.array(hi_),len(rw))
        cc=cache[key];cal=np.nanmean(f[q][w])
        if cc is None: out.append((j,int(r.person),int(r.hap),int(r.grp),r.dir,cal,np.nan,0,False,False,False));continue
        rw,lo_,hi_,n=cc;kk=np.where((cal>=lo_)&(cal<=hi_))[0];fr=((rw>=lo_[kk[0]])&(rw<=hi_[kk[0]])).sum()/n if len(kk) else 0.0
        out.append((j,int(r.person),int(r.hap),int(r.grp),r.dir,cal,fr,n,fr<=FM[0],fr<=FM[1],fr<=FM[2]))
pd.DataFrame(out,columns=['idx','person','hap','grp','dir','run','modefreq','nref','keep01','keep025','keep05']).to_csv(D+'outputs/cpg_all/%s_s%d_INTERNAL.csv'%(OUTN,SH),index=False)
print('done',SH,len(out))
