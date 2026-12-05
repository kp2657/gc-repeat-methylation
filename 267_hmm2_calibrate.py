
import os,sys,importlib.util,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
sys.path.insert(0,HERE)
from config import IN,OUT
import numpy as np,pandas as pd
from scipy.special import logsumexp
CA=OUT+"cpg_all/"
sp=importlib.util.spec_from_file_location("m136",HERE+"153a_allele_effect141_mod.py");b=importlib.util.module_from_spec(sp);sp.loader.exec_module(b);m=b.m
P_ENTER=0.01;P_LEAVE=0.10;MINCOV=5;MINRUN=5
def matrix(j):
    parts=[m.mm[f][m.ST[f,j]:m.EN[f,j]] for f in range(len(m.mm)) if m.EN[f,j]>m.ST[f,j]]
    a=np.concatenate(parts);a=a[(a["h"]==1)|(a["h"]==2)]
    hid=a["p"].astype(np.int64)*2+(a["h"]-1);uh,hi=np.unique(hid,return_inverse=True);up,ci=np.unique(a["pos"],return_inverse=True)
    cov=np.zeros((len(uh),len(up)),np.float32);nm=np.zeros_like(cov);cov[hi,ci]=a["cov"];nm[hi,ci]=a["nm"]
    ixs=np.array(sorted(set(b.build_XY(j)[0].tolist())));keep=np.isin(uh//2,ixs)
    return uh[keep],up,nm[keep],cov[keep]
def baseline(f,cov):
    p0=np.nanmedian(f,0);p0=np.where(np.isfinite(p0),p0,0.5);p0c=np.clip(p0,0.02,0.98)
    mad=1.4826*np.nanmedian(np.abs(f-p0),0);var=np.where(np.isfinite(mad),mad,0.3)**2
    bn=np.nanmedian(np.where(cov>=MINCOV,p0c*(1-p0c)/np.maximum(cov,1),np.nan),0);bn=np.where(np.isfinite(bn),bn,0.01)
    tau2=np.maximum(var-bn,0.0025)
    return p0c,tau2
def post(f,cov,p0c,tau2,delta,sign):
    n,L=f.shape;ok=(cov>=MINCOV)&np.isfinite(f)
    sd2=tau2[None,:]+p0c[None,:]*(1-p0c[None,:])/np.maximum(cov,1)
    mu1=np.clip(p0c+sign*delta,0.0,1.0)
    def ll(mu):return np.where(ok,-0.5*np.log(sd2)-0.5*(np.nan_to_num(f)-mu[None,:])**2/sd2,0.0)
    l0=ll(p0c);l1=ll(mu1)
    lt=np.log(np.array([[1-P_ENTER,P_ENTER],[P_LEAVE,1-P_LEAVE]]))
    la=np.zeros((n,L,2));la[:,0,0]=np.log(1-P_ENTER)+l0[:,0];la[:,0,1]=np.log(P_ENTER)+l1[:,0]
    for t in range(1,L):
        for s,l in ((0,l0),(1,l1)):la[:,t,s]=logsumexp(la[:,t-1,:]+lt[:,s][None,:],axis=1)+l[:,t]
    lb=np.zeros((n,L,2))
    for t in range(L-2,-1,-1):
        for s in (0,1):lb[:,t,s]=logsumexp(lt[s][None,:]+np.stack([l0[:,t+1],l1[:,t+1]],1)+lb[:,t+1,:],axis=1)
    g=la+lb;g=g-logsumexp(g,axis=2,keepdims=True);return np.exp(g[:,:,1])
def maxrun(M):
    best=np.zeros(M.shape[0],int);c=np.zeros(M.shape[0],int)
    for t in range(M.shape[1]):
        c=np.where(M[:,t],c+1,0);best=np.maximum(best,c)
    return best
def classify(f,cov,p0c,tau2,delta,pc,pr):
    ps=[post(f,cov,p0c,tau2,delta,s) for s in (1,-1)]
    run=np.maximum(maxrun(ps[0]>=pc),maxrun(ps[1]>=pc));mx=np.maximum(ps[0].max(1),ps[1].max(1))
    lab=np.where(run>=MINRUN,"called",np.where(mx>=pr,"indeterminate","reference"))
    return lab
GRID=[(d,pc,pr) for d in (0.2,0.3,0.4) for pc in (0.95,0.99) for pr in (0.5,)]
if __name__=="__main__":
    K=pd.read_csv(CA+"run141_137k_all_calls_INTERNAL.csv")
    ids=pd.read_csv(CA+"hmm_pilot_INTERNAL.csv").idx.astype(int).tolist()
    rows=[];rng=np.random.RandomState(5)
    for j in ids:
        uh,up,nm,cov=matrix(j);f=np.where(cov>=MINCOV,nm/np.maximum(cov,1),np.nan)
        p0c,tau2=baseline(f,cov)
        kk=K[K.idx==j];old=set((kk.person.astype(np.int64)*2+(kk.hap.astype(np.int64)-1)).tolist());isold=np.array([h in old for h in uh])
        sd=np.sqrt(tau2[None,:]+p0c[None,:]*(1-p0c[None,:])/np.maximum(cov,1))
        fs=np.where(cov>=MINCOV,np.clip(p0c[None,:]+rng.randn(*f.shape)*sd,0,1),np.nan)
        for (d,pc,pr) in GRID:
            lab=classify(f,cov,p0c,tau2,d,pc,pr);ls=classify(fs,cov,p0c,tau2,d,pc,pr)
            rows.append(dict(idx=j,delta=d,pc=pc,pr=pr,nhap=len(uh),old=int(isold.sum()),both=int(((lab=="called")&isold).sum()),
                hmm=int((lab=="called").sum()),new=int(((lab=="called")&~isold).sum()),ind=int((lab=="indeterminate").sum()),ref=int((lab=="reference").sum()),
                null_called=int((ls=="called").sum()),null_ind=int((ls=="indeterminate").sum())))
        pd.DataFrame(rows).to_csv(CA+"hmm2_grid_INTERNAL.csv",index=False)
    print("DONE")
