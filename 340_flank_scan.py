import os,sys,numpy as np,pandas as pd
from scipy.stats import rankdata,norm
os.chdir('/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline')
src=open("312_fig3_examples.py").read();src=src[:src.index("from matplotlib.colors")];exec(src)
KMIN=5;KFRAC=0.25
def person_scores(j):
    uh,up,f,hg,isal=matrix(j);ix,X,Y=b.build_XY(j)
    Lp=np.nanmax(X,axis=1).astype(float);pmap={int(p):k for k,p in enumerate(ix)}
    Z=np.full(f.shape,np.nan)
    for c in range(f.shape[1]):
        v=f[:,c];ok=np.isfinite(v)
        if ok.sum()>=50: Z[ok,c]=norm.ppf(rankdata(v[ok])/(ok.sum()+1))
    sides=[up<0,up>=0]
    hs=np.full((len(uh),2),np.nan)
    for s,m in enumerate(sides):
        if m.sum()==0: continue
        zz=Z[:,m];n=np.isfinite(zz).sum(axis=1)
        with np.errstate(all='ignore'): mu=np.nanmean(zz,axis=1)
        hs[:,s]=np.where(n>=5,mu,np.nan)
    pers=(uh//2).astype(int)
    anc=pd.Series(hg).astype(str).values
    SG=np.full((len(ix),2),np.nan);SL=SG.copy();A=np.array(['?']*len(ix),dtype=object)
    df=pd.DataFrame({'p':pers,'a':anc});df=pd.concat([df,pd.DataFrame(hs,columns=['u','d'])],axis=1)
    df=df[df.p.isin(pmap)]
    g=df.groupby('p')
    mx=g[['u','d']].max();mn=g[['u','d']].min();an=g['a'].first()
    for p in mx.index:
        k=pmap[int(p)];SG[k]=mx.loc[p].values;SL[k]=mn.loc[p].values;A[k]=an.loc[p]
    return Lp,A,SG,SL
def stat(Lv,sv,rng):
    N=len(sv)
    if N<40: return -np.inf,0
    rk=rankdata(sv);o=np.lexsort((rng.random(N),-Lv));Ls=Lv[o];cs=np.cumsum(rk[o]);k=np.arange(1,N+1)
    ok=(k>=KMIN)&(k<=N*KFRAC);bd=np.ones(N,bool);bd[:-1]=Ls[:-1]>Ls[1:];ok&=bd
    if ok.sum()==0: return -np.inf,0
    with np.errstate(all='ignore'): z=((cs/k)-(N+1)/2)/np.sqrt((N+1)*(N-k)/(12*k))
    z=np.where(ok,z,-np.inf);i=int(np.argmax(z));return float(z[i]),int(k[i])
def allstat(L,S,rng):
    r=[]
    for c in range(2):
        v=np.isfinite(S[:,c]);r.append(stat(L[v],S[v,c],rng)) if v.sum()>=40 else r.append((-np.inf,0))
    return r
def scan_locus(j,B=1000,seed=1):
    rng=np.random.default_rng(seed+j);Lp,A,SG,SL=person_scores(j)
    og=allstat(Lp,SG,rng);ol=allstat(Lp,-SL,rng)
    obsg=max(o[0] for o in og);obsl=max(o[0] for o in ol)
    ug=np.unique(A);grp=[np.where(A==a)[0] for a in ug]
    cg=cl=0
    for bb in range(B):
        Lq=Lp.copy()
        for gi in grp: Lq[gi]=Lp[rng.permutation(gi)]
        pg=max(o[0] for o in allstat(Lq,SG,rng));pl=max(o[0] for o in allstat(Lq,-SL,rng))
        cg+=pg>=obsg;cl+=pl>=obsl
    pgn=(1+cg)/(B+1);pln=(1+cl)/(B+1)
    return dict(idx=j,npers=len(Lp),gain_z=obsg,gain_k=max(og)[1],gain_p=pgn,loss_z=obsl,loss_k=max(ol)[1],loss_p=pln,p=min(1,2*min(pgn,pln)))
