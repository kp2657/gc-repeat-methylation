#!/usr/bin/env python3
# 129b: per locus x ancestry emission fit. Two-state beta-binomial mixture (w,p0,p1,rho0,rho1) by ML on that unit's (cov,methylated) records.
# Pre-set pass/fail rule: two-state if 0.01<=w<=0.99 and p1-p0>=0.3. Stable if the fits on person-parity halves agree (|dp0|<=0.05,|dp1|<=0.10,|dw|<=0.10, both halves two-state).
# Fit adequate if weighted total-variation distance between observed and predicted fraction-bin distribution (cov>=9) <= 0.05.
import os,sys,importlib.util,numpy as np,pandas as pd
from multiprocessing import Pool
from scipy.special import betaln,gammaln,expit,logit
from scipy.optimize import minimize
D=os.path.dirname(os.path.abspath(__file__))+'/'
sp=importlib.util.spec_from_file_location('m128',D+'128a_scan_null_check.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
STEP=int(os.environ.get('STEP','100'))
loci=pd.read_csv(D+'outputs/fig1/outlier_calls_v4.csv').idx.values.astype(int)[::STEP]
BINS=[0,0.0001,0.05,0.2,0.5,0.8,0.95,1.0001]
def lbb(n,k,p,rho):
    a=p*(1-rho)/rho; b=(1-p)*(1-rho)/rho
    return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)+betaln(k+a,n-k+b)-betaln(a,b)
def comps(th,n,k):
    w=expit(th[0]); p0=expit(th[1]); p1=expit(th[2]); r0=0.0001+0.9*expit(th[3]); r1=0.0001+0.9*expit(th[4])
    return np.log(1-w)+lbb(n,k,p0,r0), np.log(w)+lbb(n,k,p1,r1),(w,p0,p1,r0,r1)
def fit2(n,k,c):
    f=lambda th: -(c*np.logaddexp(*comps(th,n,k)[:2])).sum()/c.sum()
    best=None
    for init in ([-1,-4,2,-3,-3],[0,-3,1,-1,-1],[-2,-5,3,-4,-4]):
        r=minimize(f,np.array(init,float),method='Nelder-Mead',options={'maxiter':2500,'xatol':1e-3,'fatol':1e-8})
        if best is None or r.fun<best.fun: best=r
    return best
def fit1(n,k,c):
    f=lambda th: -(c*lbb(n,k,expit(th[0]),0.0001+0.9*expit(th[1]))).sum()/c.sum()
    r=minimize(f,np.array([-1.0,-2.0]),method='Nelder-Mead',options={'maxiter':1500}); return r
def table(n,k):
    u,c=np.unique(n*1000+k,return_counts=True); return (u//1000).astype(float),(u%1000).astype(float),c.astype(float)
def tvd(th,n,k,c):
    s=n>=9; tot=c[s].sum()
    if tot==0: return np.nan
    acc=0.0
    for nv in np.unique(n[s]):
        ss=s&(n==nv); tn=c[ss].sum(); ks=np.arange(0,int(nv)+1).astype(float); nn=np.full(len(ks),float(nv))
        a,b,_=comps(th,nn,ks); pk=np.exp(np.logaddexp(a,b))
        pr=np.histogram(ks/nv,bins=BINS,weights=pk)[0]; ob=np.histogram(k[ss]/nv,bins=BINS,weights=c[ss])[0]/tn
        acc+=tn*0.5*np.abs(ob-pr).sum()
    return acc/tot
def istwo(w,p0,p1): return (0.01<=w<=0.99) and (p1-p0>=0.3)
def one(j):
    out=[]
    parts=[m.mm[f][m.ST[f,j]:m.EN[f,j]] for f in range(len(m.mm)) if m.EN[f,j]>m.ST[f,j]]
    if not parts: return out
    a=np.concatenate(parts); a=a[((a['h']==1)|(a['h']==2))&(a['cov']>=1)]
    if len(a)==0: return out
    g=m.pg[a['p'].astype(int)]
    for gi in range(5):
        s=g==gi; b=a[s]
        npers=len(np.unique(b['p']))
        if npers<25: continue
        n=b['cov'].astype(np.int64); k=b['nm'].astype(np.int64)
        N,K,C=table(n,k); r=fit2(N,K,C); w,p0,p1,r0,r1=comps(r.x,N,K)[2]
        ll2=-r.fun*C.sum(); r1f=fit1(N,K,C); ll1=-r1f.fun*C.sum()
        t=tvd(r.x,N,K,C)
        hs=[]
        for par in (0,1):
            h=(b['p'].astype(int)%2)==par
            Nh,Kh,Ch=table(n[h],k[h]); rh=fit2(Nh,Kh,Ch); hs.append(comps(rh.x,Nh,Kh)[2])
        two=istwo(w,p0,p1)
        stab=(istwo(*hs[0][:3]) and istwo(*hs[1][:3]) and abs(hs[0][1]-hs[1][1])<=0.05 and abs(hs[0][2]-hs[1][2])<=0.10 and abs(hs[0][0]-hs[1][0])<=0.10) if two else (not istwo(*hs[0][:3]) and not istwo(*hs[1][:3]))
        cls=('two' if two else 'single')+('_pass' if (stab and t<=0.05) else '_fail')
        out.append((int(j),gi,npers,int(C.sum()),w,p0,p1,r0,r1,ll2,ll1,t,hs[0][0],hs[0][1],hs[0][2],hs[1][0],hs[1][1],hs[1][2],bool(stab),cls))
    return out
if __name__=='__main__':
    cols=['idx','gi','npers','nrec','w','p0','p1','rho0','rho1','ll2','ll1','tvd','wA','p0A','p1A','wB','p0B','p1B','stable','cls']
    rows=[]
    with Pool(16) as P:
        for k,o in enumerate(P.imap_unordered(one,loci)):
            rows+=o
            if k%20==0: print(k,len(loci),len(rows),flush=True)
    pd.DataFrame(rows,columns=cols).to_csv(D+'outputs/cpg_all/emission_units_INTERNAL.csv',index=False); print('DONE129b',len(rows),flush=True)
