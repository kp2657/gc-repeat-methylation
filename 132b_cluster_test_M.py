#!/usr/bin/env python3
# 132b (geometry in raw methylation units, floor 0.02; spike values M~clip(c+-0.5)+read noise). Based on 132a: separated-cluster test within the locus's own distribution, per window (W 5,8,12; >=100 fully covered haplotypes), with spike-ins.
# z=(window mean - bulk median)/sqrt(tau2+se2). Statistic per tail: max over cut positions i (cluster = top n_U points, 3<=n_U<=max(5,0.2n)) of gap/max(bulk spacing(30 below), cluster spacing, 0.05).
# Null: smoothed bootstrap from the critical-bandwidth (unimodal) KDE (Silverman), variance-preserving, same statistic, B=199. p=(1+#Tb>=Tobs)/(B+1).
# Spike-ins: replace f*n random haplotypes (f=0.005,0.01,0.03) with values shifted 0.5 toward the opposite state; rerun the test on the spiked sample.
import os,sys,importlib.util,time,numpy as np,pandas as pd
from multiprocessing import Pool
from scipy.ndimage import gaussian_filter1d
D=os.path.dirname(os.path.abspath(__file__))+'/'
sp=importlib.util.spec_from_file_location('m128',D+'128a_scan_null_check.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
STEP=int(os.environ.get('STEP','100')); WS=(5,8,12); MINHAP=100; MING=25; B=199; KB=30; FL=0.02; FS=(0.005,0.01,0.03)
loci=pd.read_csv(D+'outputs/fig1/outlier_calls_v4.csv').idx.values.astype(int)[::STEP]
def nmodes(a,h):
    lo,hi=a.min()-3*h,a.max()+3*h; c,_=np.histogram(a,bins=1024,range=(lo,hi)); bw=(hi-lo)/1024
    s=gaussian_filter1d(c.astype(float),max(h/bw,0.3),mode='constant'); t=1e-6*s.max()
    return int(((s[1:-1]>s[:-2]+t)&(s[1:-1]>=s[2:])).sum()+(1 if s[0]>s[1]+t else 0)+(1 if s[-1]>s[-2]+t else 0))
def hcrit(a):
    lo,hi=(a.max()-a.min())/1024,(a.max()-a.min())
    for _ in range(14):
        mid=np.sqrt(lo*hi)
        if nmodes(a,mid)<=1: hi=mid
        else: lo=mid
    return hi
def T(S):
    n=S.shape[1]; nmax=max(5,int(0.2*n)); I=np.arange(n-nmax,n-2)
    g=S[:,I]-S[:,I-1]; sb=(S[:,I-1]-S[:,I-1-KB])/KB; nU=n-I; sa=(S[:,-1:]-S[:,I])/(nU-1)
    r=g/np.maximum(np.maximum(sb,sa),FL); k=r.argmax(1); return r.max(1),nU[k]
def test(z,rng):
    a=np.sort(z); n=len(a); h=hcrit(a); mu=a.mean(); v=a.var()
    idx=rng.randint(0,n,(B,n)); X=mu+(a[idx]-mu+h*rng.randn(B,n))/np.sqrt(1+h*h/max(v,1e-12)); X.sort(1)
    out=[]
    for sg in (1,-1):
        S1=(a if sg==1 else -a[::-1])[None,:]; Sb=X if sg==1 else -X[:,::-1]
        t,nu=T(S1); tb,_=T(Sb); out.append((float(t[0]),int(nu[0]),(1+int((tb>=t[0]).sum()))/(B+1)))
    return out,h
def one(j):
    rows=[]; rng=np.random.RandomState(int(j)+99)
    parts=[m.mm[f][m.ST[f,j]:m.EN[f,j]] for f in range(len(m.mm)) if m.EN[f,j]>m.ST[f,j]]
    if not parts: return rows
    a=np.concatenate(parts); a=a[(a['h']==1)|(a['h']==2)]
    if len(a)==0: return rows
    hid=a['p'].astype(np.int64)*2+(a['h'].astype(np.int64)-1); uh,hi=np.unique(hid,return_inverse=True)
    up,ci=np.unique(a['pos'],return_inverse=True); nc=len(up)
    if nc<5: return rows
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
                (tu,nuu,pu),(td,nud,pd_),=test(M,rng)[0]; hcr=test.__defaults__ if False else None
                row=[int(j),gi,W,s,len(z),round(float(c),3),tu,nuu,pu,td,nud,pd_]
                dirn=1 if c<0.5 else -1; Mo=np.clip(c+0.5*dirn,0,1)
                for f in FS:
                    k=max(1,int(round(f*len(z)))); zz=M.copy(); sel=rng.choice(len(z),k,replace=False); zz[sel]=np.clip(Mo+rng.randn(k)*np.sqrt((Mo*(1-Mo)+0.01)/(C[sel]/W)),0,1)
                    res,_=test(zz,rng); row.append(res[0][2] if dirn==1 else res[1][2])
                rows.append(tuple(row))
    return rows
if __name__=='__main__':
    cols=['idx','gi','W','s0','n','center','Tup','nUup','pup','Tdn','nUdn','pdn','p_s005','p_s01','p_s03']; rows=[]; t0=time.time()
    with Pool(16) as P:
        for k,o in enumerate(P.imap_unordered(one,loci)):
            rows+=o
            if k%10==0: print(k,len(loci),len(rows),round(time.time()-t0),flush=True)
    pd.DataFrame(rows,columns=cols).to_csv(D+'outputs/cpg_all/cluster_test_v2_INTERNAL.csv',index=False); print('DONE132b',len(rows),round(time.time()-t0),flush=True)
