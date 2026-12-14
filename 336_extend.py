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
_H=pd.read_csv(CA+"popall_BH_autosomal_INTERNAL.csv");_H=[int(i) for i in _H[_H.q<.05].idx]
tasks=[("hit",j) for j in _H]+[("jadhav",j) for j in jid if j not in _H]
tasks=[t for i,t in enumerate(tasks) if i%NSH==SH]
OUT=CA+"extend_s%d_INTERNAL.csv"%SH

def runs3(G,pos):
    n,m=G.shape;out=np.zeros(n,bool)
    if m<3: return out
    for a in range(m-2):
        ok=G[:,a]&G[:,a+1]&G[:,a+2]&((pos[a+2]-pos[a])<=1000);out|=ok
    return out
def corestretch(g,pos):
    m=len(g);s=set()
    for a in range(m-2):
        if g[a] and g[a+1] and g[a+2] and (pos[a+2]-pos[a])<=1000: s|={a,a+1,a+2}
    if not s: return None
    s=sorted(s);segs=[[s[0],s[0]]]
    for k in s[1:]:
        if k==segs[-1][1]+1: segs[-1][1]=k
        else: segs.append([k,k])
    return max(segs,key=lambda t:t[1]-t[0])
def one(j):
    uh,up,f,hg,isal=matrix(j);ix,X,Y=b.build_XY(j);L={}
    for k,p in enumerate(ix):
        for h in (0,1): L[int(p)*2+h]=X[k,h]
    ln=np.array([L.get(int(h),np.nan) for h in uh]);ok=np.isfinite(ln)&(ln>0);uh,f=uh[ok],f[ok]
    up=np.asarray(up,float);pe=uh//2;out=[]
    if len(uh)<500 or f.shape[1]<3: return [{"idx":j,"skip":1}]
    with np.errstate(all="ignore"):
        q=lambda p:np.nanquantile(f,p,axis=0)
        fin=np.isfinite(f);Gg=fin&(f>=q(.995)+0.15);Gl=fin&(f<=q(.005)-0.15);Eg=fin&(f>=q(.975));El=fin&(f<=q(.025))
    for dr,G,E in (("gain",Gg,Eg),("loss",Gl,El)):
        hc=np.where(runs3(G,up))[0];npers=len(set(pe[hc]))
        if npers<3: out.append({"idx":j,"dir":dr,"npers":npers,"skip":0});continue
        m=f.shape[1];cov=np.zeros(m);covc=np.zeros(m);cn=[];en=[]
        for i in hc:
            st=corestretch(G[i],up)
            if st is None: continue
            lo,hi=st;covc[lo:hi+1]+=1;cn.append(hi-lo+1)
            while lo-1>=0 and E[i,lo-1]: lo-=1
            while hi+1<m and E[i,hi+1]: hi+=1
            cov[lo:hi+1]+=1;en.append(hi-lo+1)
        def cons(c):
            k=np.where(c>=0.5*len(cn))[0]
            if len(k)==0: return None
            runs=np.split(k,np.where(np.diff(k)>1)[0]+1);r=max(runs,key=len);return int(up[r[0]]),int(up[r[-1]]),len(r)
        ce=cons(cov);cc=cons(covc)
        out.append({"idx":j,"dir":dr,"npers":npers,"nhap":len(hc),"core_med_ncpg":float(np.median(cn)),"ext_med_ncpg":float(np.median(en)),
            "core_cons_start":cc[0] if cc else None,"core_cons_end":cc[1] if cc else None,"core_cons_ncpg":cc[2] if cc else None,
            "ext_cons_start":ce[0] if ce else None,"ext_cons_end":ce[1] if ce else None,"ext_cons_ncpg":ce[2] if ce else None,"locus_ncpg":m,"skip":0})
    return out
rows=[]
for tag,j in tasks:
    try: r=one(j)
    except Exception as e: r=[{"idx":j,"skip":9,"err":repr(e)[:60]}]
    for x in r: x["set"]=tag;rows.append(x)
    print(tag,j,len(r),flush=True);pd.DataFrame(rows).to_csv(OUT,index=False)
print("DONE",flush=True)
