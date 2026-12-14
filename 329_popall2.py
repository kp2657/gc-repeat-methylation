"""329: as 328 but statistic = rank of the longest called person (max), region extents recorded. frozen 2026-12-10. """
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
tasks=[("all",j) for j in sorted(set(en2.idx.astype(int)))]
tasks=[t for i,t in enumerate(tasks) if i%NSH==SH]
OUT=CA+"popall2_s%d_INTERNAL.csv"%SH
def runs3(G,pos):
    n,m=G.shape;out=np.zeros(n,bool)
    if m<3: return out
    for a in range(m-2):
        ok=G[:,a]&G[:,a+1]&G[:,a+2]&((pos[a+2]-pos[a])<=1000);out|=ok
    return out
def one(j):
    uh,up,f,hg,isal=matrix(j);ix,X,Y=b.build_XY(j);L={}
    for k,p in enumerate(ix):
        for h in (0,1): L[int(p)*2+h]=X[k,h]
    ln=np.array([L.get(int(h),np.nan) for h in uh]);ok=np.isfinite(ln)&(ln>0);uh,f,hg,ln=uh[ok],f[ok],np.asarray(hg)[ok],ln[ok]
    up=np.asarray(up);pe=uh//2;res={"idx":j,"nhap":len(uh)}
    if len(uh)<500 or f.shape[1]<3: res["skip"]=1;return res
    with np.errstate(all="ignore"):
        qh=np.nanquantile(f,0.995,axis=0);ql=np.nanquantile(f,0.005,axis=0)
        Gg=np.isfinite(f)&(f>=qh+0.15);Gl=np.isfinite(f)&(f<=ql-0.15)
    up_,inv=np.unique(pe,return_inverse=True);P=len(up_)
    pl=np.full(P,-1.0)
    for i in range(len(uh)): pl[inv[i]]=max(pl[inv[i]],ln[i])
    pg=np.zeros(P,int)
    for i in range(len(uh)): pg[inv[i]]=int(hg[i])
    rk=rankdata(pl)/P
    for nm,G in (("gain",Gg),("loss",Gl)):
        hc=runs3(G,up);pc=np.zeros(P,bool)
        for i in np.where(hc)[0]: pc[inv[i]]=True
        k=int(pc.sum());res[nm+"_pers"]=k;res[nm+"_frac"]=round(k/P,4)
        if k>=1:
            rs_=[];re_=[];rn_=[]
            for i in np.where(hc)[0]:
                g=G[i];fl=np.where(g)[0]
                if len(fl)<3: continue
                st=[];a=0
                for a in range(len(g)-2):
                    if g[a] and g[a+1] and g[a+2] and (up[a+2]-up[a])<=1000: st+=[a,a+1,a+2]
                if st: rs_.append(up[min(st)]);re_.append(up[max(st)]);rn_.append(len(set(st)))
            if rs_: res[nm+"_rs"]=int(np.median(rs_));res[nm+"_re"]=int(np.median(re_));res[nm+"_rn"]=float(np.median(rn_))
        if k<3 or k>=P*0.5: res[nm+"_p"]=np.nan;res[nm+"_eff"]=np.nan;continue
        obs=rk[pc].max();gi=[np.where(pg==g)[0] for g in np.unique(pg)];c=0
        for _ in range(B):
            lab=np.zeros(P,bool)
            for ii in gi:
                kk=int(pc[ii].sum())
                if kk: lab[rs.choice(ii,kk,replace=False)]=True
            c+=rk[lab].max()>=obs
        if c<=20:
            for _ in range(98000):
                lab=np.zeros(P,bool)
                for ii in gi:
                    kk=int(pc[ii].sum())
                    if kk: lab[rs.choice(ii,kk,replace=False)]=True
                c+=rk[lab].max()>=obs
            res[nm+"_p"]=(1+c)/(1+100000)
        else: res[nm+"_p"]=(1+c)/(1+B)
        res[nm+"_eff"]=round(float(obs),3)
    res["skip"]=0;return res
rows=[]
for tag,j in tasks:
    try:r=one(j)
    except Exception as e:r={"idx":j,"skip":9,"err":repr(e)[:60]}
    r["set"]=tag;rows.append(r);pd.DataFrame(rows).to_csv(OUT,index=False);print(tag,j,{k:r.get(k) for k in ("gain_pers","gain_p","loss_pers","loss_p","skip")},flush=True)
print("DONE",len(rows))
