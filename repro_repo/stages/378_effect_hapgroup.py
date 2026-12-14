import sys,os,glob
SH=int(sys.argv[1]);NSH=int(sys.argv[2])
exec(open('344_cpgfirst_scan.py').read())
from collections import defaultdict
_gg=defaultdict(lambda: pd.DataFrame({'person':[],'hap':[]}));_gg.update(b.g);b.g=_gg
PEN=1.5;KFRAC=0.05
DENSE=sorted(set(int(round(5*1.3**i)) for i in range(0,30)))
oo=pd.read_csv('outputs/fig1/outlier_allele_counts.csv');kun=dict(zip(oo.idx.astype(int),oo.k_union))
def prep3(j):
    uh,up,f,hg,isal=matrix(j);ix,X,Y=b.build_XY(j);X=np.asarray(X,float)
    pmap={int(p):k for k,p in enumerate(ix)};pers=(uh//2).astype(int);hp=(uh%2).astype(int)
    keep=np.array([p in pmap for p in pers]);f=f[keep];pers=pers[keep];hp=hp[keep];hg=np.asarray(hg)[keep]
    pi=np.array([pmap[int(p)] for p in pers]);hl=X[pi,hp]
    ok=np.isfinite(hl)&(np.isfinite(f).mean(1)>0);f=f[ok];hl=hl[ok];A=np.asarray(hg).astype(str)[ok]
    Z=np.full(f.shape,np.nan)
    for c in range(f.shape[1]):
        v=f[:,c];o=np.isfinite(v)
        if o.sum()>=50: Z[o,c]=norm.ppf(rankdata(v[o])/(o.sum()+1))
    G=np.where(np.isfinite(Z),Z,-np.inf);Ll=np.where(np.isfinite(Z),-Z,-np.inf)
    return up,hl,A,G,Ll,f

from scipy.stats import rankdata as _rd
CALLS=pd.read_csv(CA+"hap5_called_t4_INTERNAL.csv").drop_duplicates(["idx","dir"]).reset_index(drop=True)
os.makedirs("/home/jupyter/gal2",exist_ok=True)
OUTF=CA+"effect6_s%d_INTERNAL.csv"%SH
res=[]
cache={}
for n,r in CALLS.iterrows():
    if int(r.idx)%NSH!=SH: continue
    rec=dict(idx=int(r.idx),dir=r.dir,k=int(r.k),kk=int(r.kk))
    try:
        j=int(r.idx)
        up,hl,A,G,Ll,f=prep3(j)
        Ls=np.sort(hl)[::-1];thr=Ls[int(r.k)-1];top=hl>=thr
        reg=(up>=r.rs)&(up<=r.re);hm=np.nanmean(f[:,reg],axis=1);ok=np.isfinite(hm)
        a_=hm[top&ok];o_=hm[~top&ok]
        rec.update(ngrp=int(top.sum()),nrest=int((~top).sum()),thr=float(thr),mtop=float(a_.mean()),mrest=float(o_.mean()),dmean=float(a_.mean()-o_.mean()),dmed=float(np.median(a_)-np.median(o_)),p95=float(np.percentile(o_,95)),p05=float(np.percentile(o_,5)),medtop=float(np.median(a_)))
        rk=_rd(hm[ok]);t2=top[ok];n1=t2.sum();n2=(~t2).sum()
        rec["auc"]=float((rk[t2].sum()-n1*(n1+1)/2)/(n1*n2))
        rec["frac_beyond"]=float((a_>np.percentile(o_,95)).mean() if r.dir=="gain" else (a_<np.percentile(o_,5)).mean())
        np.savez("/home/jupyter/gal2/%d_%s.npz"%(j,r.dir),hm=hm,hl=hl,top=top)
    except Exception as ex: rec["note"]=repr(ex)[:80]
    res.append(rec)
    if len(res)%10==0: pd.DataFrame(res).to_csv(OUTF,index=False)
pd.DataFrame(res).to_csv(OUTF,index=False);print("done",SH,len(res))
