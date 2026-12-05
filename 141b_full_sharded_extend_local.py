# 141a: copy of 133d with SPAN cap 5000 and relaxed run extension (EXT=0.3, 1 gap CpG). Run: python 141a_full_sharded_extend.py
#!/usr/bin/env python3
# 133a: CpG-level run-based methylation-first outlier call (field-standard structure, haplotype-adapted).
# Per locus x ancestry group: per-CpG reference = that CpG across haplotypes in the group (cov>=MINC).
# CpG flagged gain if f >= max(per-CpG q99, median+MINSHIFT); loss if f <= min(q01, median-MINSHIFT).
# Outlier run = >=RUN consecutive covered CpGs on one haplotype all flagged same direction, span <= SPAN bp.
# Length is never used. Output: per-haplotype calls (INTERNAL) + per locus x group summary.
import os,sys,importlib.util,numpy as np,pandas as pd
D=os.path.dirname(os.path.abspath(__file__))+'/'
sp=importlib.util.spec_from_file_location('m128',D+'128a_scan_null_check_local.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
STEP=int(os.environ.get('STEP','100')); RUN=int(os.environ.get('RUN','5')); SPAN=int(os.environ.get('SPAN','5000'))
MINC=int(os.environ.get('MINC','3')); MINSHIFT=float(os.environ.get('MINSHIFT','0.5')); MING=50; MINRR=int(os.environ.get('MINRR','25')); MINPF=float(os.environ.get('MINPF','0.3')); OUTN=os.environ.get('OUTN','run133'); EXT=float(os.environ.get('EXT','0.3'))
loci=pd.read_csv(D+'outputs/fig1/outlier_calls_v4.csv').idx.values.astype(int)[::STEP]
SH=int(os.environ.get('SHARD','0'));NSH=int(os.environ.get('NSH','1'));loci=loci[SH::NSH]
if os.environ.get('LOCI'): loci=np.array([int(v) for v in os.environ['LOCI'].split(',')])
calls=[];summ=[]
for _n,j in enumerate(loci):
    if _n%25==0: print('locus',_n,'of',len(loci),'calls',len(calls),flush=True)
    parts=[m.mm[f][m.ST[f,j]:m.EN[f,j]] for f in range(len(m.mm)) if m.EN[f,j]>m.ST[f,j]]
    if not parts: continue
    a=np.concatenate(parts); a=a[(a['h']==1)|(a['h']==2)]
    if len(a)==0: continue
    hid=a['p'].astype(np.int64)*2+(a['h']-1); uh,hi=np.unique(hid,return_inverse=True)
    up,ci=np.unique(a['pos'],return_inverse=True); nc=len(up)
    if nc<RUN: continue
    cov=np.zeros((len(uh),nc),np.float32); nm=np.zeros_like(cov); cov[hi,ci]=a['cov']; nm[hi,ci]=a['nm']
    hg=m.pg[(uh//2).astype(int)]
    for gi in range(5):
        r=np.where(hg==gi)[0]
        if len(r)<MING: continue
        cv=cov[r].astype(np.float64); nn=nm[r].astype(np.float64)
        with np.errstate(invalid='ignore',divide='ignore'): f=np.where(cv>=MINC,nn/cv,np.nan)
        ok=np.isfinite(f)
        if ok.sum()==0: continue
        with np.errstate(all='ignore'):
            med=np.nanmedian(f,0); q99=np.nanquantile(f,0.99,axis=0); q01=np.nanquantile(f,0.01,axis=0)
        enough=ok.sum(0)>=MING
        hi_t=np.maximum(q99,med+MINSHIFT); lo_t=np.minimum(q01,med-MINSHIFT)
        gain=ok&(f>=hi_t[None,:])&enough[None,:]; loss=ok&(f<=lo_t[None,:])&enough[None,:]
        ng=0;nl=0;nt=0
        for hh in range(len(r)):
            cols=np.where(ok[hh]&enough)[0]  # covered CpGs in order
            if len(cols)<RUN: continue
            nt+=1
            for dirn,fl in (('gain',gain),('loss',loss)):
                fv=fl[hh,cols]; best=None; s=0
                while s<len(cols):
                    if not fv[s]: s+=1; continue
                    e=s
                    while e+1<len(cols) and fv[e+1]: e+=1
                    if e-s+1>=RUN and up[cols[e]]-up[cols[s]]<=SPAN:
                        if best is None or e-s>best[1]-best[0]: best=(s,e)
                    s=e+1
                if best is not None:
                    s,e=best
                    sgn=1.0 if dirn=='gain' else -1.0
                    dv=(sgn*(f[hh,cols]-med[cols])>=EXT)
                    miss=0;i=s
                    while i>0:
                        i-=1
                        if dv[i]: s=i;miss=0
                        else:
                            miss+=1
                            if miss>=2: break
                    miss=0;i=e
                    while i+1<len(cols):
                        i+=1
                        if dv[i]: e=i;miss=0
                        else:
                            miss+=1
                            if miss>=2: break
                    cc=cols[s:e+1]
                    rr=cv[hh,cc].sum(); pf=nn[hh,cc].sum()/rr
                    if rr<MINRR or abs(pf-float(np.mean(med[cc])))<MINPF: continue
                    calls.append((int(j),gi,int(uh[r[hh]]//2),int(uh[r[hh]]%2+1),dirn,int(up[cc[0]]),int(up[cc[-1]]),len(cc),float(pf),float(np.mean(med[cc])),float(rr)))
                    if dirn=='gain': ng+=1
                    else: nl+=1
        summ.append((int(j),gi,len(r),nt,ng,nl))
pd.DataFrame(calls,columns=['idx','grp','person','hap','dir','start','end','ncpg','meanf','refmed','rr']).to_csv(D+'outputs/cpg_all/'+OUTN+'_calls_INTERNAL.csv',index=False)
pd.DataFrame(summ,columns=['idx','grp','nhap','ntested','ngain','nloss']).to_csv(D+'outputs/cpg_all/'+OUTN+'_summary_INTERNAL.csv',index=False)
print('done',len(loci),'loci',len(calls),'calls')
