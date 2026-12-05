#!/usr/bin/env python3
# 135a: per-call reference check. For every outlier call (run133d), compare the call's run methylation to the reference haplotypes
# (same ancestry group, covering >=60% of the call's own CpGs, >=3 CpGs) over that same window. keep = call is outside the central 95% (q2.5-q97.5) of the reference.
import os,importlib.util,numpy as np,pandas as pd
D=os.path.dirname(os.path.abspath(__file__))+'/'
sp=importlib.util.spec_from_file_location('m128',D+'128a_scan_null_check_local.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
SH=int(os.environ.get('SHARD','0'));NSH=int(os.environ.get('NSH','1'));TAG=os.environ.get('TAG','run133d_all');OUTN=os.environ.get('OUTN','run135')
c=pd.read_csv(D+'outputs/cpg_all/'+TAG+'_calls_INTERNAL.csv');loci=sorted(c.idx.unique())[SH::NSH];out=[]
for _n,j in enumerate(loci):
    if _n%25==0: print('locus',_n,'of',len(loci),flush=True)
    cj=c[c.idx==j]
    parts=[m.mm[f][m.ST[f,j]:m.EN[f,j]] for f in range(len(m.mm)) if m.EN[f,j]>m.ST[f,j]]
    if not parts: continue
    a=np.concatenate(parts);a=a[(a['h']==1)|(a['h']==2)]
    hid=a['p'].astype(np.int64)*2+(a['h']-1);uh,hi=np.unique(hid,return_inverse=True);up,ci=np.unique(a['pos'],return_inverse=True)
    cov=np.zeros((len(uh),len(up)),np.float32);nm=np.zeros_like(cov);cov[hi,ci]=a['cov'];nm[hi,ci]=a['nm']
    f=np.where(cov>=5,nm/np.maximum(cov,1),np.nan);hg=m.pg[(uh//2).astype(int)];pos={h:i for i,h in enumerate(uh)};cache={}
    for r in cj.itertuples():
        q=pos.get(int(r.person)*2+int(r.hap)-1)
        if q is None: continue
        w=(up>=r.start)&(up<=r.end)
        if w.sum()<1: continue
        key=(int(r.grp),int(r.start),int(r.end))
        if key not in cache:
            cv=np.isfinite(f[:,w]).sum(1)>=max(3,int(0.6*w.sum()));sel=(hg==r.grp)&cv
            rw=np.nanmean(f[sel][:,w],axis=1);rw=rw[np.isfinite(rw)]
            cache[key]=(np.quantile(rw,0.025),np.quantile(rw,0.5),np.quantile(rw,0.975),len(rw)) if len(rw)>=5 else (np.nan,np.nan,np.nan,len(rw))
        lo,med,hi_,n=cache[key];cal=np.nanmean(f[q][w])
        keep=bool(np.isfinite(lo) and ((cal>hi_) if r.dir=='gain' else (cal<lo)))
        out.append((j,int(r.person),int(r.hap),int(r.grp),r.dir,cal,lo,med,hi_,n,keep))
pd.DataFrame(out,columns=['idx','person','hap','grp','dir','run','ref_lo','ref_med','ref_hi','nref','keep']).to_csv(D+'outputs/cpg_all/%s_s%d_INTERNAL.csv'%(OUTN,SH),index=False)
print('done',SH,len(out))
