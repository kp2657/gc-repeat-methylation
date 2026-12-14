"""328 (all tested loci, adaptive B up to 1e5; otherwise identical to 327, frozen): Jadhav-style population-percentile call + person-level length permutation (frozen 2026-12-09).
Per CpG, across all haplotypes at the locus (length-blind): gain if m >= q99.5 + 0.15, loss if m <= q0.5 - 0.15.
Hap called if >=3 consecutive CpGs flagged (first-last position span <=1000 bp). Person called if either hap called.
Test: mean within-locus length rank (person max allele length) of called persons vs permutation of called labels within ancestry, B=2000, one-sided (long). Needs >=3 called persons.
Sets: jadhav records, the 157 route-M loci, 250 random tested loci (calibration QQ). argv: shard nshards"""
import sys,numpy as np,pandas as pd
from scipy.stats import rankdata
SH=int(sys.argv[1]);NSH=int(sys.argv[2])
src=open("312_fig3_examples.py").read();src=src[:src.index("from matplotlib.colors")];exec(src)
B=2000;rs=np.random.default_rng(100+SH)
J=pd.read_csv(CA+"jadhav_route_M_check_INTERNAL.csv");J=J[J.idx.notna()];jid=sorted(set(J.idx.astype(int)))
coh=pd.read_csv(CA+"fig3_coherence157_INTERNAL.csv");r157=sorted(set(coh.idx.astype(int)))
en2=pd.read_csv(CA+"enrich135_all_INTERNAL.csv");pool=sorted(set(en2.idx.astype(int))-set(r157)-set(jid))
rnd=[int(i) for i in np.random.default_rng(5).choice(pool,250,replace=False)]
_P0=pd.concat([pd.read_csv(CA+"popall_s%d_INTERNAL.csv"%s) for s in range(4)]);_P0["pp"]=_P0[["gain_p","loss_p"]].min(axis=1)
_P0=_P0.sort_values("pp",na_position="last");_D=set(pd.read_csv(CA+"scan1_part1_INTERNAL.csv").idx.astype(int))
_o=[int(i) for i in _P0.idx if int(i) not in _D];_rest=[int(i) for i in sorted(set(en2.idx.astype(int))) if int(i) not in _D and int(i) not in set(_o)]
tasks=[("all",j) for j in _o+_rest]
tasks=[t for i,t in enumerate(tasks) if i%NSH==SH]
OUT=CA+"scan1b_s%d_INTERNAL.csv"%SH

from scipy.stats import norm
NULLQ=0.005;RSH=2
def nscore(f):
    Z=np.full(f.shape,np.nan)
    for k in range(f.shape[1]):
        col=f[:,k];ok=np.isfinite(col)
        if ok.sum()>=20: Z[ok,k]=norm.ppf((rankdata(col[ok])-0.5)/ok.sum())
    return Z
def pairs_(pos):
    m=len(pos);return [(a,bb) for a in range(m-2) for bb in range(a+2,m) if pos[bb]-pos[a]<=1000]
def scan(Z,pr):
    n=Z.shape[0];Zf=np.nan_to_num(Z);fin=np.isfinite(Z).astype(float)
    cs=np.concatenate([np.zeros((n,1)),np.cumsum(Zf,1)],1);cn=np.concatenate([np.zeros((n,1)),np.cumsum(fin,1)],1)
    gm=np.full(n,-np.inf);lm=np.full(n,np.inf);ga=np.zeros(n,int);gb=np.zeros(n,int);la=np.zeros(n,int);lb=np.zeros(n,int)
    byA={}
    for a,bb in pr: byA.setdefault(a,[]).append(bb)
    ar=np.arange(n)
    for a in sorted(byA):
        bs=np.array(byA[a]);w=bs-a+1
        S=(cs[:,bs+1]-cs[:,a:a+1])/np.sqrt(w)[None,:];V=(cn[:,bs+1]-cn[:,a:a+1])==w[None,:]
        Sg=np.where(V,S,-np.inf);kk=Sg.argmax(1);v=Sg[ar,kk];u=v>gm;gm=np.where(u,v,gm);ga=np.where(u,a,ga);gb=np.where(u,bs[kk],gb)
        Sl=np.where(V,S,np.inf);kk=Sl.argmin(1);v=Sl[ar,kk];u=v<lm;lm=np.where(u,v,lm);la=np.where(u,a,la);lb=np.where(u,bs[kk],lb)
    return gm,lm,ga,gb,la,lb
def one(j):
    uh,up,f,hg,isal=matrix(j);ix,X,Y=b.build_XY(j);L={}
    for k,p in enumerate(ix):
        for h in (0,1): L[int(p)*2+h]=X[k,h]
    ln=np.array([L.get(int(h),np.nan) for h in uh]);ok=np.isfinite(ln)&(ln>0);uh,f,hg,ln=uh[ok],f[ok],np.asarray(hg)[ok],ln[ok]
    up=np.asarray(up,float);pe=uh//2;res={"idx":j,"nhap":len(uh)}
    if len(uh)<500 or f.shape[1]<3: res["skip"]=1;return res
    pr=pairs_(up)
    if not pr: res["skip"]=2;return res
    Z=nscore(f);gm,lm,ga,gb,la,lb=scan(Z,pr)
    rg=np.random.default_rng(7+j);n,m=Z.shape;ng=[];nl=[]
    for _ in range(RSH):
        k=rg.integers(1,m,size=n);idx=(np.arange(m)[None,:]+k[:,None])%m
        g2,l2,_,_,_,_=scan(np.take_along_axis(Z,idx,1),pr);ng.append(g2);nl.append(l2)
    ng=np.concatenate(ng);nl=np.concatenate(nl);ng=ng[np.isfinite(ng)];nl=nl[np.isfinite(nl)]
    cg=np.quantile(ng,1-NULLQ);cl=np.quantile(nl,NULLQ);res["cut_g"]=round(float(cg),2);res["cut_l"]=round(float(cl),2)
    up_,inv=np.unique(pe,return_inverse=True);P=len(up_);pl=np.full(P,-1.0)
    for i in range(len(uh)): pl[inv[i]]=max(pl[inv[i]],ln[i])
    pg=np.zeros(P,int)
    for i in range(len(uh)): pg[inv[i]]=int(hg[i])
    rk=rankdata(pl)/P
    for nm,hc,A,Bb in (("gain",np.isfinite(gm)&(gm>cg),ga,gb),("loss",np.isfinite(lm)&(lm<cl),la,lb)):
        pc=np.zeros(P,bool)
        for i in np.where(hc)[0]: pc[inv[i]]=True
        k=int(pc.sum());res[nm+"_pers"]=k;res[nm+"_frac"]=round(k/P,4)
        if k>=1:
            res[nm+"_rs"]=int(np.median([up[A[i]] for i in np.where(hc)[0]]));res[nm+"_re"]=int(np.median([up[Bb[i]] for i in np.where(hc)[0]]));res[nm+"_rn"]=float(np.median([Bb[i]-A[i]+1 for i in np.where(hc)[0]]))
        if k<3 or k>=P*0.5: res[nm+"_p"]=np.nan;res[nm+"_eff"]=np.nan;continue
        obs=rk[pc].mean();gi=[np.where(pg==g)[0] for g in np.unique(pg)];cc=0;NB=2000
        for it in range(20000):
            lab=np.zeros(P,bool)
            for ii in gi:
                kk=int(pc[ii].sum())
                if kk: lab[rs.choice(ii,kk,replace=False)]=True
            cc+=rk[lab].mean()>=obs
            if it==NB-1 and cc>20: NB=it+1;break
        else: NB=20000
        res[nm+"_p"]=(1+cc)/(1+NB);res[nm+"_eff"]=round(float(obs),3)
    res["skip"]=0;return res
rows=[]
for tag,j in tasks:
    try:r=one(j)
    except Exception as e:r={"idx":j,"skip":9,"err":repr(e)[:60]}
    r["set"]=tag;rows.append(r);pd.DataFrame(rows).to_csv(OUT,index=False);print(tag,j,{k:r.get(k) for k in ("gain_pers","gain_p","loss_pers","loss_p","skip")},flush=True)
print("DONE",len(rows))
