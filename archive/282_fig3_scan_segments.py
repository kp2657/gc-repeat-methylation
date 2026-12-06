import os,sys,importlib.util,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE);os.chdir(HERE)
import numpy as np,pandas as pd
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
R7=pd.read_csv(h2.CA+"rule7_alleles_INTERNAL.csv");MARG=0.15;FL=1000;FDR=0.10
def kad(row):
    best=0.0;cur=0.0;cs=-1;bs=-1;be=-1
    for i,v in enumerate(row):
        if v!=v: continue
        if cur<=0: cs=i;cur=0.0
        cur+=v
        if cur>best: best=cur;bs=cs;be=i
    return best,bs,be
def thr(sc,null,fdr):
    for t in np.sort(np.unique(sc)):
        n=(sc>=t).sum()
        if n>0 and (sc[null]>=t).sum()/n<=fdr: return t
    return None
rows=[];summ=[]
for j in (1802,5395,4370,3083):
    r=R7[R7.idx==j].set_index("hapid");uh,up,nm,cov=h2.matrix(j)
    f=np.where(cov>=h2.MINCOV,nm/np.maximum(cov,1),np.nan);cs=(up>=-FL)&(up<=FL);F=f[:,cs];U=up[cs];p0=np.nanmedian(F,0)
    ok=np.isfinite(F).sum(1)>=0.5*F.shape[1];sc_=r.reindex(uh).seed_class.values;null=(sc_=="ref")
    for dn,sg in (("gain",1),("loss",-1)):
        D=sg*(F-p0[None,:])-MARG;res=np.array([kad(x) for x in D]);s=res[:,0]
        t=thr(s[ok],null[ok],FDR)
        if t is None: summ.append((j,dn,None,0,"-","-","-"));continue
        o=ok&(s>=t)&(~null)
        a=res[o,1].astype(int);b=res[o,2].astype(int);st=U[a];en=U[b];L=b-a+1
        cov_c=np.zeros(len(U))
        for x,y in zip(a,b): cov_c[x:y+1]+=1
        reg=U[cov_c>=0.5*o.sum()] if o.sum() else []
        edge=float(np.mean((a==0)|(b==len(U)-1)))
        summ.append((j,dn,round(float(t),2),int(o.sum()),"median seg %d..%d len %d CpGs"%(np.median(st),np.median(en),np.median(L)),"consensus %s"%("%d..%d"%(reg.min(),reg.max()) if len(reg) else "none"),"edge-hit %.2f"%edge))
        rows.append(pd.DataFrame(dict(idx=j,hapid=uh[o],dir=dn,score=s[o],seg_start=st,seg_end=en,seg_ncpg=L)))
pd.concat(rows).to_csv(h2.CA+"scan282_segments_INTERNAL.csv",index=False)
for x in summ: print(*x,flush=True)
