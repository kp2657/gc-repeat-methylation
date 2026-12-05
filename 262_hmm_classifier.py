
import os,sys,importlib.util,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
sys.path.insert(0,HERE)
from config import IN,OUT
import numpy as np,pandas as pd
from scipy.special import logsumexp
CA=OUT+"cpg_all/"
sp=importlib.util.spec_from_file_location("m136",HERE+"153a_allele_effect141_mod.py");b=importlib.util.module_from_spec(sp);sp.loader.exec_module(b);m=b.m
# ---- frozen HMM parameters (spec) ----
DELTA=0.4; P_ENTER=0.02; P_LEAVE=0.10; COVCAP=30; MINCOV=5; MINRUN=5; POST_CALL=0.9; POST_REF=0.1
def matrix(j):
    parts=[m.mm[f][m.ST[f,j]:m.EN[f,j]] for f in range(len(m.mm)) if m.EN[f,j]>m.ST[f,j]]
    a=np.concatenate(parts);a=a[(a["h"]==1)|(a["h"]==2)]
    hid=a["p"].astype(np.int64)*2+(a["h"]-1);uh,hi=np.unique(hid,return_inverse=True);up,ci=np.unique(a["pos"],return_inverse=True)
    cov=np.zeros((len(uh),len(up)),np.float32);nm=np.zeros_like(cov);cov[hi,ci]=a["cov"];nm[hi,ci]=a["nm"]
    ixs=np.array(sorted(set(b.build_XY(j)[0].tolist())));keep=np.isin(uh//2,ixs)
    return uh[keep],up,nm[keep],cov[keep]
def post_shift(nm,cov,p0,sign):
    n,L=nm.shape
    p1=np.clip(p0+sign*DELTA,0.02,0.98);p0c=np.clip(p0,0.02,0.98)
    ok=cov>=MINCOV
    c=np.minimum(cov,COVCAP);k=np.where(cov>0,nm*c/np.maximum(cov,1),0)
    l0=np.where(ok,k*np.log(p0c)+(c-k)*np.log(1-p0c),0.0)
    l1=np.where(ok,k*np.log(p1)+(c-k)*np.log(1-p1),0.0)
    lt=np.log(np.array([[1-P_ENTER,P_ENTER],[P_LEAVE,1-P_LEAVE]]))
    la=np.zeros((n,L,2));la[:,0,0]=np.log(1-P_ENTER)+l0[:,0];la[:,0,1]=np.log(P_ENTER)+l1[:,0]
    for t in range(1,L):
        for s,l in ((0,l0),(1,l1)):
            la[:,t,s]=logsumexp(la[:,t-1,:]+lt[:,s][None,:],axis=1)+l[:,t]
    lb=np.zeros((n,L,2))
    for t in range(L-2,-1,-1):
        for s in (0,1):
            lb[:,t,s]=logsumexp(lt[s][None,:]+np.stack([l0[:,t+1],l1[:,t+1]],1)+lb[:,t+1,:],axis=1)
    g=la+lb;g=g-logsumexp(g,axis=2,keepdims=True)
    return np.exp(g[:,:,1])
def maxrun(x):
    best=c=0
    for v in x:
        c=c+1 if v else 0;best=max(best,c)
    return best
def classify(j):
    uh,up,nm,cov=matrix(j)
    f=np.where(cov>=MINCOV,nm/np.maximum(cov,1),np.nan);p0=np.nanmedian(f,0);p0=np.where(np.isfinite(p0),p0,0.5)
    out=[]
    ps={s:post_shift(nm,cov,p0,s) for s in (1,-1)}
    lab=np.array(["reference"]*len(uh),dtype=object);dr=np.array([""]*len(uh),dtype=object)
    for i in range(len(uh)):
        best=("reference",0,"")
        for s,name in ((1,"gain"),(-1,"loss")):
            pp=ps[s][i];r=maxrun(pp>=POST_CALL)
            if r>=MINRUN and r>best[1]:best=("called",r,name)
        if best[0]=="called":lab[i]="called";dr[i]=best[2]
        else:
            mx=max(ps[1][i].max(),ps[-1][i].max())
            if mx>=POST_REF:lab[i]="indeterminate"
    return uh,lab,dr,len(up)
if __name__=="__main__":
    K=pd.read_csv(CA+"run141_137k_all_calls_INTERNAL.csv")
    en=pd.read_csv(CA+"enrich141nd5k_all_INTERNAL.csv");hits=sorted(en[en.bh<0.05].idx.astype(int))
    rng=np.random.RandomState(2);tested=sorted(en.idx.astype(int))
    ids=sorted(set(rng.choice(hits,30,replace=False))|set(rng.choice(tested,30,replace=False)))
    rows=[]
    for j in ids:
        d=dict(idx=j,hit=int(j in set(hits)))
        try:
            uh,lab,dr,nc=classify(j);kk=K[K.idx==j]
            old=set((kk.person.astype(np.int64)*2+(kk.hap.astype(np.int64)-1)).tolist());isold=np.array([h in old for h in uh])
            d.update(ncpg=nc,nhap=len(uh),old_called=int(isold.sum()),hmm_called=int((lab=="called").sum()),both=int(((lab=="called")&isold).sum()),
                     old_not_hmm_ref=int((isold&(lab=="reference")).sum()),old_not_hmm_ind=int((isold&(lab=="indeterminate")).sum()),
                     hmm_new=int(((lab=="called")&~isold).sum()),ref=int((lab=="reference").sum()),ind=int((lab=="indeterminate").sum()),
                     ref_among_oldref=float(((lab=="called")&~isold).sum()/max((~isold).sum(),1)))
        except Exception as e:d["err"]=str(e)[:80]
        rows.append(d);pd.DataFrame(rows).to_csv(CA+"hmm_pilot_INTERNAL.csv",index=False)
    print("DONE",len(rows))
