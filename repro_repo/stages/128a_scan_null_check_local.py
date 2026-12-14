#!/usr/bin/env python3
# 128a: stage-1 calibration of the window-scan mixture test. Scan all windows W 5..12; statistic = max over windows of the mixture log-likelihood ratio
# (bulk Gaussian vs bulk + pi * mirror-state component, pi on a grid). Null = simulated loci from the fitted bulk (shared latent haplotype level + binomial reads on real coverage).
# p = (1+#sim max >= obs)/(B+1). Check: p should be near-uniform apart from a lower tail.
import os,sys,glob,time,numpy as np,pandas as pd
from multiprocessing import Pool
D=os.path.dirname(os.path.abspath(__file__))+'/'; R=os.path.expanduser('~/hap_rows2_local/')
STEP=int(os.environ.get('STEP','150')); B=int(os.environ.get('B','49')); WS=range(5,13); MING=50; MINHAP=100
PIS=np.array([0.002,0.005,0.01,0.02,0.05,0.1,0.2])
pers=np.array([int(l.strip()) for l in open(D+'outputs/cpg_all/persons_copy_from_home.txt')]); NPER=len(pers)
anc=pd.read_csv(glob.glob(os.path.expanduser('~/workspace/vwb-aou-datasets-controlled-v9/')+'v9/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv')[0],sep=chr(9))
amap=dict(zip(anc.research_id.astype(str),anc.ancestry_pred)); GR=['afr','amr','eas','eur','sas']
pg=np.array([GR.index(amap[str(p)]) if amap.get(str(p)) in GR else -1 for p in pers])
ix=np.load(D+'outputs/cpg_all/hap_rows2_index.npz'); files=ix['files']; ST=ix['starts']; EN=ix['ends']
mm=[np.load(R+f,mmap_mode='r') for f in files]
loci=pd.read_csv(D+'outputs/fig1/outlier_calls_v4.csv').idx.values.astype(int)[::STEP]
def scan(cov,nm,q):
    n,nc=cov.shape; z=np.zeros((n,1))
    cc=np.concatenate([z,np.cumsum(cov>=3,1)],1); cs=np.concatenate([z,np.cumsum(cov,1)],1)
    nms=np.concatenate([z,np.cumsum(nm,1)],1); eq=np.concatenate([z,np.cumsum(cov*q[None,:],1)],1)
    best=(0.0,0,0,0.0)
    for W in WS:
        for s in range(0,nc-W+1):
            full=(cc[:,s+W]-cc[:,s])==W
            if full.sum()<MINHAP: continue
            C=cs[full,s+W]-cs[full,s]; M=(nms[full,s+W]-nms[full,s])/C; E=(eq[full,s+W]-eq[full,s])/C
            E=np.clip(E+np.median(M-E),0,1)
            se2=(E*(1-E)+0.01)/(C/W)
            mad=1.4826*np.median(np.abs((M-E)-np.median(M-E)))
            sd=np.sqrt(max(mad**2-np.median(se2),0)+se2)
            E1=np.where(np.abs(1-2*E)>=0.3,np.clip(1-E,0.05,0.95),E)
            dd=np.exp(np.clip(-0.5*((M-E1)/sd)**2+0.5*((M-E)/sd)**2,-50,50))
            L=np.log1p(PIS[:,None]*(dd[None,:]-1)).sum(1); k=int(L.argmax())
            if L[k]>best[0]: best=(float(L[k]),W,s,float(PIS[k]))
    return best
def one(j):
    rng=np.random.RandomState(int(j)+7); out=[]
    parts=[mm[f][ST[f,j]:EN[f,j]] for f in range(len(mm)) if EN[f,j]>ST[f,j]]
    if not parts: return out
    a=np.concatenate(parts); a=a[(a['h']==1)|(a['h']==2)]
    if len(a)==0: return out
    hid=a['p'].astype(np.int64)*2+(a['h']-1); uh,hi=np.unique(hid,return_inverse=True)
    up,ci=np.unique(a['pos'],return_inverse=True); nc=len(up)
    if nc<5: return out
    cov=np.zeros((len(uh),nc),np.float32); nm=np.zeros_like(cov); cov[hi,ci]=a['cov']; nm[hi,ci]=a['nm']
    hg=pg[(uh//2).astype(int)]
    for gi in range(5):
        r=np.where(hg==gi)[0]
        if len(r)<MING: continue
        cv=cov[r].astype(np.float64); nn=nm[r].astype(np.float64); t0=time.time()
        with np.errstate(invalid='ignore',divide='ignore'):
            f=np.where(cv>=3,nn/cv,np.nan); q=np.nanmedian(f,0)
        q=np.where(np.isnan(q),np.nanmedian(q) if np.isfinite(np.nanmedian(q)) else 0.5,q)
        sc=cv.sum(1); okh=sc>0
        d=((nn-cv*q[None,:]).sum(1)[okh]/sc[okh]); sv=(cv*q*(1-q)).sum(1)[okh]/sc[okh]**2
        tau2=max((1.4826*np.median(np.abs(d-np.median(d))))**2-np.median(sv),0)
        obs=scan(cv,nn,q)
        if obs[1]==0: continue
        sims=[]
        for b in range(B):
            u=rng.normal(0,np.sqrt(tau2),(len(r),1)); p=np.clip(q[None,:]+u,0,1)
            sims.append(scan(cv,rng.binomial(cv.astype(int),p).astype(np.float64),q)[0])
        sims=np.array(sims)
        out.append((int(j),gi,len(r),nc,obs[0],obs[1],obs[2],obs[3],(1+(sims>=obs[0]).sum())/(B+1),float(np.median(sims)),round(time.time()-t0,1)))
    return out
if __name__=='__main__':
    cols=['idx','gi','n','nc','S','W','s0','pi','p','simmed','sec']
    rows=[]; t0=time.time()
    with Pool(16) as P:
        for k,o in enumerate(P.imap_unordered(one,loci)):
            rows+=o
            if k%10==0:
                print(k,len(loci),len(rows),round(time.time()-t0),flush=True); pd.DataFrame(rows,columns=cols).to_csv(D+'outputs/cpg_all/scan_check_INTERNAL.csv',index=False)
    pd.DataFrame(rows,columns=cols).to_csv(D+'outputs/cpg_all/scan_check_INTERNAL.csv',index=False); print('DONE128a',len(rows),flush=True)
