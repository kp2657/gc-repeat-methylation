import sys,os,glob
SH=int(sys.argv[1]);NSH=int(sys.argv[2])
exec(open('344_cpgfirst_scan.py').read())
from collections import defaultdict
_gg=defaultdict(lambda: pd.DataFrame({'person':[],'hap':[]}));_gg.update(b.g);b.g=_gg
PEN=1.5;KFRAC=0.05
DENSE=sorted(set(int(round(5*1.3**i)) for i in range(0,30)))
oo=pd.read_csv('outputs/fig1/outlier_allele_counts.csv');kun=dict(zip(oo.idx.astype(int),oo.k_union))
def dyn(j,NB=3):
    global KGRID
    rng=np.random.default_rng(j);up,Lp,A,G,Ll=prep(j);Rg=rankmat(G);Rl=rankmat(Ll);N=len(Lp)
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
OUT=CA+'cpgfirst_dyn2_s%d_INTERNAL.csv'%SH
rows=pd.read_csv(OUT).to_dict('records') if os.path.exists(OUT) else []
rows=[r for r in rows if not isinstance(r.get('err'),str)]
done={int(r['idx']) for r in rows}
for n,j in enumerate(mine):
    if j in done: continue
    try: rows.append(dyn(j))
    except Exception as e: rows.append(dict(idx=j,err=repr(e)[:60]))
    if n%10==0: pd.DataFrame(rows).to_csv(OUT,index=False);print(n,len(mine),flush=True)
pd.DataFrame(rows).to_csv(OUT,index=False);print('DONE',flush=True)
