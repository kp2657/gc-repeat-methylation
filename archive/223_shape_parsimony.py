
import pandas as pd,numpy as np,os,pickle,glob
P=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
O=P+"outputs/";R=O+"run_2026-12-01/"
m=pd.read_csv(R+"shape221_INTERNAL.csv");ids=set(m.idx.astype(int))
MINSEG=30;RNG=0.10
def sse_seg(cs,cs2,a,b):
    n=b-a;s=cs[b]-cs[a];return (cs2[b]-cs2[a])-s*s/n
def fit(L,y):
    o=np.argsort(L,kind="stable");L=L[o];y=y[o];n=len(y)
    cs=np.concatenate([[0],np.cumsum(y)]);cs2=np.concatenate([[0],np.cumsum(y*y)])
    s0=sse_seg(cs,cs2,0,n)
    # candidate cut indices at length boundaries
    bd=np.where(np.diff(L)>0)[0]+1
    bd=bd[(bd>=MINSEG)&(bd<=n-MINSEG)]
    if len(bd)>80: bd=bd[np.linspace(0,len(bd)-1,80).astype(int)]
    res={"flat":(n*np.log(max(s0,1e-12)/n)+1*np.log(n),None)}
    xc=L-L.mean();sxx=(xc**2).sum()
    if sxx>0:
        b1=(xc*(y-y.mean())).sum()/sxx;sl=s0-b1*b1*sxx
        fr=abs(b1)*(L.max()-L.min())
        res["linear"]=(n*np.log(max(sl,1e-12)/n)+2*np.log(n),dict(rng=fr,sign=np.sign(b1),r2=1-sl/max(s0,1e-12)))
        X=np.vstack([np.ones(n),xc,xc**2]).T
        try:
            co=np.linalg.lstsq(X,y,rcond=None)[0];sq=((y-X@co)**2).sum()
            vx=-co[1]/(2*co[2]) if co[2]!=0 else np.nan
            grid=np.linspace(L.min(),L.max(),50)-L.mean();fv=co[0]+co[1]*grid+co[2]*grid**2
            frac=(vx-xc.min())/(xc.max()-xc.min()) if np.isfinite(vx) else np.nan
            res["quad"]=(n*np.log(max(sq,1e-12)/n)+3*np.log(n),dict(rng=fv.max()-fv.min(),vfrac=frac,curv=np.sign(co[2]),r2=1-sq/max(s0,1e-12)))
        except Exception: pass
    if len(bd):
        best=None
        for k in bd:
            sse=sse_seg(cs,cs2,0,k)+sse_seg(cs,cs2,k,n)
            if best is None or sse<best[0]: best=(sse,k)
        k=best[1];m1=cs[k]/k;m2=(cs[n]-cs[k])/(n-k)
        res["step"]=(n*np.log(max(best[0],1e-12)/n)+3*np.log(n),dict(rng=abs(m2-m1),sign=np.sign(m2-m1),frac=k/n,r2=1-best[0]/max(s0,1e-12),minor=min(k,n-k)))
        if len(bd)>=2:
            best3=None
            sub=bd[np.linspace(0,len(bd)-1,min(len(bd),40)).astype(int)]
            for i,a in enumerate(sub):
                for b in sub[i+1:]:
                    if b-a<MINSEG: continue
                    sse=sse_seg(cs,cs2,0,a)+sse_seg(cs,cs2,a,b)+sse_seg(cs,cs2,b,n)
                    if best3 is None or sse<best3[0]: best3=(sse,a,b)
            if best3:
                _,a,b=best3;ms=[cs[a]/a,(cs[b]-cs[a])/(b-a),(cs[n]-cs[b])/(n-b)]
                res["seg3"]=(n*np.log(max(best3[0],1e-12)/n)+5*np.log(n),dict(rng=max(ms)-min(ms),ms=ms,r2=1-best3[0]/max(s0,1e-12),minor=min(a,b-a,n-b)))
    return res,n

def label(res):
    cand={k:v[1] for k,v in res.items() if k!="flat" and v[1] is not None}
    if not cand: return "independent","flat",0.0,0.0,0
    order=["linear","step","quad","seg3"]
    best_r2=max(c["r2"] for c in cand.values())
    pick=None
    prev=-1
    for k in order:
        if k in cand and cand[k]["r2"]>=best_r2-0.02:
            pick=k;break
    info=cand[pick]
    if pick=="linear": lab="graded"
    elif pick=="step": lab="step-off"
    elif pick=="quad":
        vf=info["vfrac"]
        if np.isfinite(vf) and 0.1<vf<0.9: lab="hump" if info["curv"]<0 else "valley"
        else: lab="graded"
    else:
        ms=info["ms"]
        if ms[1]>max(ms[0],ms[2]): lab="hump"
        elif ms[1]<min(ms[0],ms[2]): lab="valley"
        else: lab="graded"
    return lab,pick,info["rng"],info["r2"],info.get("minor",-1)
rows=[]
for p in sorted(glob.glob(O+"cpg_all/reg170i_all_s*_alleles_INTERNAL.pkl")):
    D=pickle.load(open(p,"rb"))
    for j in D:
        if int(j) not in ids: continue
        d=D[j];L=np.asarray(d["L"],float);y=np.asarray(d["rm"],float);ok=~np.isnan(y);L=L[ok];y=y[ok]
        if len(np.unique(L))<2: continue
        res,n=fit(L,y);lab,mod,rng,r2,minor=label(res)
        dflat=r2
        rows.append(dict(idx=int(j),shape223=lab,model223=mod,rng223=rng,r2_223=r2,minor223=minor,n223=n))
    print("shard",os.path.basename(p),flush=True)
pd.DataFrame(rows).to_csv(R+"shape223_INTERNAL.csv",index=False)
print("DONE",len(rows),flush=True)
