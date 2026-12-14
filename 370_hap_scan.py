import sys,os,glob
SH=int(sys.argv[1]);NSH=int(sys.argv[2])
exec(open('344_cpgfirst_scan.py').read())
from collections import defaultdict
_gg=defaultdict(lambda: pd.DataFrame({'person':[],'hap':[]}));_gg.update(b.g);b.g=_gg
PEN=1.5;KFRAC=0.05
DENSE=sorted(set(int(round(5*1.3**i)) for i in range(0,30)))
oo=pd.read_csv('outputs/fig1/outlier_allele_counts.csv');kun=dict(zip(oo.idx.astype(int),oo.k_union))
def prep2(j):
    """Paired within-person statistic: per CpG, Z(long hap) - Z(other hap); persons with equal allele lengths get a random long/other labelling (symmetric null); group = top-k by longest allele."""
    uh,up,f,hg,isal=matrix(j);ix,X,Y=b.build_XY(j);X=np.asarray(X,float)
    pmap={int(p):k for k,p in enumerate(ix)};pers=(uh//2).astype(int);hp=(uh%2).astype(int)
    keep=np.array([p in pmap for p in pers]);uh=uh[keep];f=f[keep];pers=pers[keep];hp=hp[keep];hg=np.asarray(hg)[keep]
    Z=np.full(f.shape,np.nan)
    for c in range(f.shape[1]):
        v=f[:,c];ok=np.isfinite(v)
        if ok.sum()>=50: Z[ok,c]=norm.ppf(rankdata(v[ok])/(ok.sum()+1))
    pi=np.array([pmap[int(p)] for p in pers]);n=len(ix);m=f.shape[1]
    Hh=np.full((n,2,m),np.nan);Hh[pi,hp,:]=Z
    A=np.array(['?']*n,dtype=object);A[pi]=np.asarray(hg).astype(str)
    het=np.isfinite(X).all(axis=1)
    lg=np.where(X[:,0]!=X[:,1],X[:,1]>X[:,0],np.random.default_rng(j).random(n)<0.5)
    Zl=np.where(lg[:,None],Hh[:,1],Hh[:,0]);Zo=np.where(lg[:,None],Hh[:,0],Hh[:,1])
    D=Zl;sel=het&np.isfinite(D).any(axis=1)
    G=np.where(np.isfinite(D),D,-np.inf)[sel];Ll=np.where(np.isfinite(D),-D,-np.inf)[sel]
    return up,np.nanmax(X,axis=1)[sel],A[sel],G,Ll
def dyn(j,NB=6):
    global KGRID
    rng=np.random.default_rng(j);up,Lp,A,G,Ll=prep2(j);Rg=rankmat(G);Rl=rankmat(Ll);N=len(Lp)
    kmax=int(min(0.05*N,max(110,4*float(kun.get(j,0)))));Ls=np.sort(np.asarray(Lp,float))[::-1];d_=Ls[:-1]-Ls[1:];kk=np.where(d_>0)[0]+1;kk=kk[(kk>=5)&(kk<=kmax)];kk=kk[np.argsort(-d_[kk-1])[:25]];KGRID=sorted(set(k for k in DENSE if 5<=k<=kmax)|set(int(x) for x in kk)|set(k for k in (7,10,15,20,30,50,75,110) if k<=kmax))
    out=dict(idx=j,npers=N,kmax=kmax)
    for nm,R in (('gain',Rg),('loss',Rl)):
        o=stat(Lp,R,up,rng,KGRID);out[nm+'_s']=round(o[0],2);out[nm+'_k']=o[1]
        if o[2]: out[nm+'_rs']=int(up[o[2][0]]);out[nm+'_re']=int(up[o[2][1]]);out[nm+'_rn']=o[2][1]-o[2][0]+1
    ug=np.unique(A);grp=[np.where(A==a)[0] for a in ug]
    for bb in range(NB):
        Lq=Lp.copy()
        for gi in grp: Lq[gi]=Lp[rng.permutation(gi)]
        out['g%d'%bb]=round(stat(Lq,Rg,up,rng,KGRID)[0],2);out['l%d'%bb]=round(stat(Lq,Rl,up,rng,KGRID)[0],2)
    return out
ids=np.array(sorted(oo.idx.astype(int)));np.random.default_rng(7).shuffle(ids)
mine=[int(j) for k,j in enumerate(ids) if k%NSH==SH]
if os.environ.get('LOCI'): mine=[int(x) for x in os.environ['LOCI'].split(',')]
OUT=CA+'hap3_s%d_INTERNAL.csv'%SH if not os.environ.get('LOCI') else CA+'hap3_test_INTERNAL.csv'
rows=pd.read_csv(OUT).to_dict('records') if os.path.exists(OUT) else []
rows=[r for r in rows if not isinstance(r.get('err'),str)]
done={int(r['idx']) for r in rows}
for n,j in enumerate(mine):
    if j in done: continue
    try: rows.append(dyn(j))
    except Exception as e: rows.append(dict(idx=j,err=repr(e)[:60]))
    if n%10==0: pd.DataFrame(rows).to_csv(OUT,index=False);print(n,len(mine),flush=True)
pd.DataFrame(rows).to_csv(OUT,index=False);print('DONE',flush=True)
