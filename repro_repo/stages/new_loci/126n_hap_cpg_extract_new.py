#!/usr/bin/env python3
"""126n: per-haplotype per-CpG extraction (flank CpGs only, cov>=4) for the 1,651 NEW loci, window repeat +-1000, from ~/cpg_packed_new.
Same logic as archive/126a_hap_cpg_extract.py but standalone (new bed, new packed store, person list = packed persons, sorted).
Usage: python 126n_hap_cpg_extract_new.py WORKER NW   -> ~/hap_rows_new/w<WORKER>.npy ; persons list ~/hap_rows_new/persons_new.txt"""
import os,sys,time,numpy as np
H=os.path.expanduser('~')+'/'; PK=H+'cpg_packed_new/'; OUTD=H+'hap_rows_new/'; os.makedirs(OUTD,exist_ok=True)
WK=int(sys.argv[1]); NW=int(sys.argv[2]); WIN=1000
CODE={'chr%d'%i:i for i in range(1,23)}; CODE['chrX']=23; CODE['chrY']=24
pers=sorted(int(f[:-4]) for f in os.listdir(PK) if f.endswith('.npy') and not f.endswith('.off.npy'))
if WK==0: open(OUTD+'persons_new.txt','w').write(chr(10).join(map(str,pers))+chr(10))
bed=[l.split(chr(9))[:3] for l in open(os.path.dirname(os.path.abspath(__file__))+'/../new_methyl/new1651.trgt.bed')]
bychr={}
for j,(c,a,b) in enumerate(bed):
    cc=CODE.get(c)
    if cc is None: continue
    a=int(a); b=int(b); bychr.setdefault(cc,[]).append((j,a-WIN,b+WIN,a,b))
for c in bychr: bychr[c].sort(key=lambda t:t[1])
DT=np.dtype([('j','u2'),('p','u2'),('h','u1'),('pos','i2'),('cov','u1'),('nm','u1')])
mine=list(range(WK,len(pers),NW)); t0=time.time(); out=[]; nb=0
for k,pi in enumerate(mine):
    p=pers[pi]; s_=np.load(PK+'%d.npy'%p); off=np.load(PK+'%d.off.npy'%p)
    for c,lst in bychr.items():
        seg=s_[int(off[c-1]):int(off[c])]
        if len(seg)==0: continue
        pos=seg['pos']
        if len(pos)>1 and (np.diff(pos)<0).any(): seg=seg[np.argsort(pos,kind='stable')]; pos=seg['pos']
        for j,a0,b0,ts,te in lst:
            i0=np.searchsorted(pos,a0,'left'); i1=np.searchsorted(pos,b0,'right')
            if i1-i0<1: continue
            pp=pos[i0:i1]; cv=seg['cov'][i0:i1]; keep=((pp<ts)|(pp>te))&(cv>=4)
            if not keep.any(): continue
            r=np.empty(int(keep.sum()),DT); r['j']=j; r['p']=pi; r['h']=seg['hap'][i0:i1][keep]; r['pos']=np.clip(pp[keep]-ts,-32000,32000); r['cov']=np.minimum(cv[keep],255); r['nm']=np.minimum(seg['nmod'][i0:i1][keep],255); out.append(r); nb+=len(r)
    if k%200==0: print('worker',WK,k,len(mine),'rows',nb,'sec',round(time.time()-t0),flush=True)
R=np.concatenate(out) if out else np.empty(0,DT); R=R[np.argsort(R['j'],kind='stable')]
np.save(OUTD+'w%d.npy'%WK,R); print('done126n',WK,len(R),flush=True)
