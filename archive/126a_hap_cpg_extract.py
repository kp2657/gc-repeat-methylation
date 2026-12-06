#!/usr/bin/env python3
# 126a: per-haplotype per-CpG extraction for ALL variable loci (window = repeat +-W, W=1000 as in Fig 2 window-free scripts), from cpg_packed per-person files.
# usage: python 126a_hap_cpg_extract.py START NPERS WORKER NW   (persons START..START+NPERS in steps; pilot: 0 200 0 1)
import os,sys,time,importlib.util,numpy as np,pandas as pd
sys.argv0=sys.argv[:]; a=sys.argv[1:]; START=int(a[0]); NP=int(a[1]); WK=int(a[2]); NW=int(a[3])
sys.argv=['x','10','1']
H=os.path.expanduser('~')+'/'; D=os.path.dirname(os.path.abspath(__file__))+'/'
spec=importlib.util.spec_from_file_location('m103',D+'103_cpg_person_level_window_free.py'); m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
OUTD=D+'outputs/cpg_all/hap_rows2/'; os.makedirs(OUTD,exist_ok=True)
g=m.setup(); bed=g['bed']; pers=g['pers']
oc=pd.read_csv(D+'outputs/fig1/outlier_calls_v4.csv'); loci=oc.idx.values.astype(int)
bychr={}
for j in loci:
    c=m.CODE.get(bed[j][0])
    if c is None: continue
    bychr.setdefault(c,[]).append((int(j),int(bed[j][1])-m.W,int(bed[j][2])+m.W,int(bed[j][1]),int(bed[j][2])))
for c in bychr: bychr[c].sort(key=lambda t:t[1])
DT=np.dtype([('j','u2'),('p','u2'),('h','u1'),('pos','i2'),('cov','u1'),('nm','u1')])  # pos relative to repeat start; flank CpGs only (tract excluded); cov>=3
mine=list(range(START+WK,START+NP,NW)); t0=time.time(); tot=0; nb=0
for bi in range(0,len(mine),50):
    blk=mine[bi:bi+50]; out=[]
    for pi in blk:
        p=pers[pi]; fp=m.PK+'%d.npy'%p
        if not os.path.exists(fp): continue
        s_=np.load(fp); off=np.load(m.PK+'%d.off.npy'%p)
        for c,lst in bychr.items():
            seg=s_[int(off[c-1]):int(off[c])]
            if len(seg)==0: continue
            pos=seg['pos']
            if len(pos)>1 and (np.diff(pos)<0).any(): seg=seg[np.argsort(pos,kind='stable')]; pos=seg['pos']
            for j,a0,b0,ts,te in lst:
                i0=np.searchsorted(pos,a0,'left'); i1=np.searchsorted(pos,b0,'right')
                if i1-i0<1: continue
                pp=pos[i0:i1]; cv=seg['cov'][i0:i1]; keep=((pp<ts)|(pp>te))&(cv>=3)
                if not keep.any(): continue
                r=np.empty(int(keep.sum()),DT); r['j']=j; r['p']=pi; r['h']=seg['hap'][i0:i1][keep]; r['pos']=np.clip(pp[keep]-ts,-32000,32000); r['cov']=np.minimum(cv[keep],255); r['nm']=np.minimum(seg['nmod'][i0:i1][keep],255); out.append(r)
    if out:
        R=np.concatenate(out); R=R[np.argsort(R['j'],kind='stable')]
        np.save(OUTD+'s%d_w%d_b%d.npy'%(START,WK,bi//50),R); tot+=R.nbytes; nb+=len(R)
    print('block',bi//50,'persons',len(blk),'rows',nb,'GB',round(tot/1e9,2),'sec',round(time.time()-t0),flush=True)
print('done126a',flush=True)
