#!/usr/bin/env python3
# 131a: tail-model check for the window-scan outlier test. Per locus x ancestry x window (W in 5,8,12, all positions, >=100 fully covered haplotypes) x tail (up/down):
# z=(window mean - bulk median)/sqrt(tau2+se2) (se from reads, floor 0.01; tau2 from MAD). u1=70th pct of z; exceedances E=z-u1 (>0). GPD fitted by truncated ML on E<=e_cut (e_cut=67th pct of E, i.e. ~90th pct of z).
# Calibration bin B1=(e_cut,e_chk], e_chk=90th pct of E (~97th pct of z): obs vs predicted count. B2=E>e_chk: obs vs predicted = tail excess (signal).
import os,sys,importlib.util,time,numpy as np,pandas as pd
from multiprocessing import Pool
from scipy.stats import genpareto
from scipy.optimize import minimize
D=os.path.dirname(os.path.abspath(__file__))+'/'
sp=importlib.util.spec_from_file_location('m128',D+'128a_scan_null_check.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
STEP=int(os.environ.get('STEP','100')); WS=(5,8,12); MINHAP=100; MING=25
loci=pd.read_csv(D+'outputs/fig1/outlier_calls_v4.csv').idx.values.astype(int)[::STEP]
def tailcheck(zz):
    u1=np.quantile(zz,0.70); E=zz[zz>u1]-u1; ne=len(E)
    if ne<30: return None
    E=np.sort(E); ec=np.quantile(E,0.67); ek=np.quantile(E,0.90); fs=E[E<=ec]
    if len(fs)<20 or ec<=0 or ek<=ec: return None
    def nll(th):
        xi=th[0]; sg=np.exp(th[1])
        if xi<-0.45 or xi>1.5: return 1e9
        lp=genpareto.logpdf(fs,xi,scale=sg).sum()-len(fs)*np.log(max(genpareto.cdf(ec,xi,scale=sg),1e-300))
        return 1e9 if not np.isfinite(lp) else -lp
    r=minimize(nll,[0.1,np.log(fs.mean())],method='Nelder-Mead',options={'maxiter':300,'xatol':1e-3,'fatol':1e-6})
    xi=r.x[0]; sg=np.exp(r.x[1]); G=lambda x: genpareto.cdf(x,xi,scale=sg)
    p1=ne*(G(ek)-G(ec)); p2=ne*(1-G(ek)); o1=int(((E>ec)&(E<=ek)).sum()); o2=int((E>ek).sum())
    return ne,o1,p1,o2,p2,xi,sg
def one(j):
    out=[]
    parts=[m.mm[f][m.ST[f,j]:m.EN[f,j]] for f in range(len(m.mm)) if m.EN[f,j]>m.ST[f,j]]
    if not parts: return out
    a=np.concatenate(parts); a=a[(a['h']==1)|(a['h']==2)]
    if len(a)==0: return out
    hid=a['p'].astype(np.int64)*2+(a['h'].astype(np.int64)-1); uh,hi=np.unique(hid,return_inverse=True)
    up,ci=np.unique(a['pos'],return_inverse=True); nc=len(up)
    if nc<5: return out
    cov=np.zeros((len(uh),nc)); nm=np.zeros_like(cov); cov[hi,ci]=a['cov']; nm[hi,ci]=a['nm']
    hg=m.pg[(uh//2).astype(int)]
    for gi in range(5):
        r=np.where(hg==gi)[0]
        if len(r)<2*MING: continue
        cv=cov[r]; nn=nm[r]; z0=np.zeros((len(r),1))
        cc=np.concatenate([z0,np.cumsum(cv>=3,1)],1); cs=np.concatenate([z0,np.cumsum(cv,1)],1); nms=np.concatenate([z0,np.cumsum(nn,1)],1)
        for W in WS:
            for s in range(0,nc-W+1):
                full=(cc[:,s+W]-cc[:,s])==W
                if full.sum()<MINHAP: continue
                C=cs[full,s+W]-cs[full,s]; M=(nms[full,s+W]-nms[full,s])/C; c=np.median(M)
                se2=(c*(1-c)+0.01)/(C/W); mad=1.4826*np.median(np.abs(M-c)); sd=np.sqrt(max(mad**2-np.median(se2),0)+se2); z=(M-c)/sd
                for sg_,nmz in ((1,'up'),(-1,'dn')):
                    t=tailcheck(sg_*z)
                    if t is None: out.append((int(j),gi,W,s,nmz,int(full.sum()),round(float(c),3),np.nan,np.nan,np.nan,np.nan,np.nan,np.nan,np.nan,0))
                    else: out.append((int(j),gi,W,s,nmz,int(full.sum()),round(float(c),3))+tuple(float(x) for x in t)+(1,))
    return out
if __name__=='__main__':
    cols=['idx','gi','W','s0','tail','n','center','ne','o1','p1','o2','p2','xi','sigma','ok']; rows=[]; t0=time.time()
    with Pool(16) as P:
        for k,o in enumerate(P.imap_unordered(one,loci)):
            rows+=o
            if k%20==0: print(k,len(loci),len(rows),round(time.time()-t0),flush=True)
    pd.DataFrame(rows,columns=cols).to_csv(D+'outputs/cpg_all/tailcheck_INTERNAL.csv',index=False); print('DONE131a',len(rows),round(time.time()-t0),flush=True)
