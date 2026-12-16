import os,sys,time,numpy as np,pandas as pd
from scipy.stats import rankdata,norm
os.chdir('/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline')
exec(open('/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pilot/scripts/new_shim.py').read())
ZC=1.5;PEN=1.0;GAP=200;MINRUN=3;KMIN=5;KFRAC=0.01
def prep(j):
    uh,up,f,hg,isal=matrix(j);ix,X,Y=b.build_XY(j)
    Lp=np.nanmax(X,axis=1).astype(float);pmap={int(p):k for k,p in enumerate(ix)}
    pers=(uh//2).astype(int);keep=np.array([p in pmap for p in pers]);
    uh=uh[keep];f=f[keep];pers=pers[keep];hg=np.asarray(hg)[keep]
    Z=np.full(f.shape,np.nan)
    for c in range(f.shape[1]):
        v=f[:,c];ok=np.isfinite(v)
        if ok.sum()>=50: Z[ok,c]=norm.ppf(rankdata(v[ok])/(ok.sum()+1))
    pi=np.array([pmap[int(p)] for p in pers]);n=len(ix);m=f.shape[1]
    G=np.full((n,m),-np.inf);Lo=np.full((n,m),np.inf)
    order=np.argsort(pi,kind='stable');pis=pi[order];Zs=Z[order]
    st=np.r_[0,np.where(np.diff(pis)>0)[0]+1];en=np.r_[st[1:],len(pis)]
    A=np.array(['?']*n,dtype=object)
    for s,e in zip(st,en):
        k=pis[s];blk=Zs[s:e]
        with np.errstate(all='ignore'):
            G[k]=np.nanmax(np.where(np.isnan(blk),-np.inf,blk),axis=0);Lo[k]=np.nanmin(np.where(np.isnan(blk),np.inf,blk),axis=0)
        A[k]=str(hg[order][s])
    G[~np.isfinite(G)]=np.nan;Lo[~np.isfinite(Lo)]=np.nan
    return up,Lp,A,G,-Lo
def rankmat(S):
    N,m=S.shape;R=np.zeros((N,m),np.float32)
    for c in range(m):
        v=np.isfinite(S[:,c])
        if v.sum()>=40: R[v,c]=rankdata(S[v,c])-(v.sum()+1)/2
    return R
def best_run(z,up):
    zl=np.nan_to_num(z,nan=0.0).tolist();ul=up.tolist();best=0.0;rg=None;cur=0.0;st=0
    for i in range(len(zl)):
        s=zl[i]-PEN
        if i==0 or ul[i]-ul[i-1]>GAP: cur=0.0;st=i
        if cur<=0: cur=0.0;st=i
        cur+=s
        if cur>best and i-st+1>=MINRUN and zl[st]>=ZC and zl[i]>=ZC: best=cur;rg=(st,i)
    return best,rg
def stat(Lv,R,up,rng,kgrid):
    N=len(Lv);o=np.lexsort((rng.random(N),-Lv));Ls=Lv[o];cs=np.cumsum(R[o],axis=0)
    best=0.0;bk=0;brg=None
    for k in kgrid:
        if k>N*KFRAC or k<KMIN: continue
        if k<N and Ls[k-1]==Ls[k]: continue
        z=cs[k-1]/k/np.sqrt((N+1)*(N-k)/(12.0*k))
        s,rg=best_run(z,up)
        if s>best: best=s;bk=k;brg=rg
    return best,bk,brg
KGRID=[5,7,10,15,20,30,50,75,110]
def scan_locus(j,B=1000,seed=3):
    rng=np.random.default_rng(seed+j);up,Lp,A,G,Ll=prep(j);Rg=rankmat(G);Rl=rankmat(Ll)
    og=stat(Lp,Rg,up,rng,KGRID);ol=stat(Lp,Rl,up,rng,KGRID)
    ug=np.unique(A);grp=[np.where(A==a)[0] for a in ug];cg=cl=0
    for bb in range(B):
        Lq=Lp.copy()
        for gi in grp: Lq[gi]=Lp[rng.permutation(gi)]
        cg+=stat(Lq,Rg,up,rng,KGRID)[0]>=og[0];cl+=stat(Lq,Rl,up,rng,KGRID)[0]>=ol[0]
    pg=(1+cg)/(B+1);pl=(1+cl)/(B+1)
    def rr(o):
        return (int(up[o[2][0]]),int(up[o[2][1]]),o[2][1]-o[2][0]+1) if o[2] else (None,None,0)
    a=rr(og);c=rr(ol)
    return dict(idx=j,npers=len(Lp),gain_s=og[0],gain_k=og[1],gain_p=pg,gain_rs=a[0],gain_re=a[1],gain_rn=a[2],loss_s=ol[0],loss_k=ol[1],loss_p=pl,loss_rs=c[0],loss_re=c[1],loss_rn=c[2],p=min(1,2*min(pg,pl)))
