#!/usr/bin/env python3
# 129a: stage 1 of the two-state HMM test. Emission model: per haplotype-CpG record (cov n, methylated k) ~ mixture of two beta-binomial states
# (p0,rho0) unmethylated and (p1,rho1) methylated, weight w. Fitted by ML on the pooled (n,k) table from sampled loci; check by posterior-predictive and split-half stability.
import os,sys,importlib.util,numpy as np,pandas as pd
from scipy.special import betaln,gammaln,expit,logit,logsumexp
from scipy.optimize import minimize
D=os.path.dirname(os.path.abspath(__file__))+'/'
sp=importlib.util.spec_from_file_location('m128',D+'128a_scan_null_check.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
STEP=int(os.environ.get('STEP','100'))
loci=pd.read_csv(D+'outputs/fig1/outlier_calls_v4.csv').idx.values.astype(int)[::STEP]
tabs=[]
for j in loci:
    parts=[m.mm[f][m.ST[f,j]:m.EN[f,j]] for f in range(len(m.mm)) if m.EN[f,j]>m.ST[f,j]]
    if not parts: continue
    a=np.concatenate(parts); a=a[(a['h']==1)|(a['h']==2)]
    if len(a)==0: continue
    n=a['cov'].astype(np.int64); k=a['nm'].astype(np.int64); ok=n>=1
    n=n[ok]; k=k[ok]
    if len(n)==0: continue
    u,c=np.unique(n*1000+k,return_counts=True); tabs.append((int(j),u//1000,u%1000,c))
print('loci',len(tabs),flush=True)
def pool(sel):
    key={}
    for t in sel:
        for n,k,c in zip(t[1],t[2],t[3]): key[(n,k)]=key.get((n,k),0)+c
    ks=np.array(list(key.keys())); return ks[:,0].astype(float),ks[:,1].astype(float),np.array(list(key.values()),float)
def lbb(n,k,p,rho):
    a=p*(1-rho)/rho; b=(1-p)*(1-rho)/rho
    return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)+betaln(k+a,n-k+b)-betaln(a,b)
def comps(th,n,k):
    w=expit(th[0]); p0=expit(th[1]); p1=expit(th[2]); r0=0.0001+0.9*expit(th[3]); r1=0.0001+0.9*expit(th[4])
    return np.log(1-w)+lbb(n,k,p0,r0), np.log(w)+lbb(n,k,p1,r1),(w,p0,p1,r0,r1)
def fit(n,k,c):
    f=lambda th: -(c*np.logaddexp(*comps(th,n,k)[:2])).sum()/c.sum()
    best=None
    for init in ([0,-3.5,2.0,-3,-3],[-1,-4,1.0,-1,-1]):
        r=minimize(f,np.array(init,float),method='Nelder-Mead',options={'maxiter':4000,'xatol':1e-4,'fatol':1e-9})
        if best is None or r.fun<best.fun: best=r
    return best
n,k,c=pool(tabs); print('records',int(c.sum()),'unique',len(n),flush=True)
r=fit(n,k,c); w,p0,p1,r0,r1=comps(r.x,n,k)[2]
print('POOLED w %.3f p0 %.4f p1 %.4f rho0 %.4f rho1 %.4f'%(w,p0,p1,r0,r1),flush=True)
for nm_,sel in (('even',tabs[0::2]),('odd',tabs[1::2])):
    nn,kk,cc=pool(sel); rr=fit(nn,kk,cc); ww=comps(rr.x,nn,kk)[2]
    print('SPLIT',nm_,'w %.3f p0 %.4f p1 %.4f rho0 %.4f rho1 %.4f'%ww,flush=True)
# posterior predictive: share of records by fraction bin within coverage bins
l0,l1,_=comps(r.x,n,k); pm=np.exp(np.logaddexp(l0,l1)); fr=k/n
bins=[0,0.0001,0.05,0.2,0.5,0.8,0.95,1.0001]
for lo,hi in ((1,3),(4,8),(9,15),(16,30),(31,500)):
    s=(n>=lo)&(n<=hi); tot=c[s].sum()
    # predicted: for each coverage level present, expected share at each (n,k) is pmf; build by summing over all k for the observed n totals
    nl=np.unique(n[s]); ob=np.zeros(len(bins)-1); pr=np.zeros(len(bins)-1)
    for nv in nl:
        tn=c[s&(n==nv)].sum(); ks=np.arange(0,int(nv)+1)
        pk=np.exp(np.logaddexp(comps(r.x,np.full(len(ks),float(nv)),ks.astype(float))[0],comps(r.x,np.full(len(ks),float(nv)),ks.astype(float))[1]))
        pr+=tn*np.histogram(ks/nv,bins=bins,weights=pk)[0]
    ob=np.histogram(fr[s],bins=bins,weights=c[s])[0]
    print('PPC cov %d-%d'%(lo,hi),'obs',np.round(ob/tot,4).tolist(),'pred',np.round(pr/tot,4).tolist(),flush=True)
print('DONE129a',flush=True)
