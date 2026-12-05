#!/usr/bin/env python3
# 138t: build SuSiE regions (>=5 CpGs) for the length-dependent hits from the kept 137 calls, then launch 138a.
import os,sys,subprocess,importlib.util,numpy as np,pandas as pd
D=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/');C=D+'outputs/cpg_all/'
sp=importlib.util.spec_from_file_location('m128',D+'128a_scan_null_check_local.py');m=importlib.util.module_from_spec(sp);sys.argv=[sys.argv[0]];sp.loader.exec_module(m)
OD=C+'region_means141/';os.makedirs(OD,exist_ok=True)
for f in os.listdir(OD): os.remove(OD+f)
bed=[l.rstrip().split(chr(9)) for l in open(D+'inputs/trgt_v2/adv12034.trgt.bed')]
E=pd.read_csv(C+'enrich141_all_INTERNAL.csv');hits=sorted(E[E.bh<0.05].idx);cc=pd.read_csv(C+'run141_137k_all_calls_INTERNAL.csv');rows=[];MINC=5
for n,j in enumerate(hits):
    j=int(j);d=cc[cc.idx==j]
    parts=[m.mm[f][m.ST[f,j]:m.EN[f,j]] for f in range(len(m.mm)) if m.EN[f,j]>m.ST[f,j]]
    if len(d)==0 or not parts: continue
    a=np.concatenate(parts);up=np.unique(a['pos']).astype(int);s0=int(bed[j][1])
    cnt=np.array([((d.start.values<=u)&(d.end.values>=u)).sum() for u in up])
    sel=np.where(cnt>=0.2*len(d))[0]
    if len(sel)>=MINC: lo_,hi_=sel.min(),sel.max()
    elif len(up)>=MINC:
        w=np.convolve(cnt,np.ones(MINC),'valid');lo_=int(np.argmax(w));hi_=lo_+MINC-1
    else: continue
    gd=d.dir.astype(str).str.startswith('g').mean()
    rows.append(dict(idx=j,grp='hit169',chrom=bed[j][0],lo=s0+int(up[lo_]),hi=s0+int(up[hi_]),beta=(1 if gd>0.5 else -1)*0.3,ncpg=int(hi_-lo_+1),ncalls=len(d)))
    if n%20==0: print('prog',n,len(hits),flush=True)
T=pd.DataFrame(rows);T[['idx','grp','chrom','lo','hi','beta']].to_csv(OD+'targets.csv',index=False);T.to_csv(OD+'targets_info_INTERNAL.csv',index=False)
print(len(T),'loci; ncpg',T.ncpg.describe().round(1).to_dict(),'width',(T.hi-T.lo).describe().round(0).to_dict(),flush=True)
subprocess.Popen('cd '+D+' && nohup python -u 143a_region_means.py 8 > logs/143a.log 2>&1 &',shell=True);print('138a launched',flush=True)
