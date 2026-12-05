
import os,glob,warnings,numpy as np,pandas as pd
from scipy.optimize import least_squares
warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
RUN=HERE+"outputs/run_2026-12-01/"
MS=3;MINA=30
def logi(p,x): return p[0]+(p[1]-p[0])/(1+np.exp(-(x-p[2])/p[3]))
def fit(x,y,w,N,iL,iR):
    R=x.max()-x.min();gap=np.median(np.diff(x));xl=x[iL]+0.5*gap;xh=x[N-1-iR]-0.5*gap
    ym=np.average(y,weights=w);tot=(w*(y-ym)**2).sum();best=None;sw=np.sqrt(w)
    if xl>=xh: return None
    for q in np.linspace(0.1,0.9,7):
        for sc in (0.03,0.1,0.3):
            p0=[y[:iL+1].mean(),y[N-1-iR:].mean(),xl+q*(xh-xl),max(sc*R,R/200)]
            try: f=least_squares(lambda p:sw*(y-logi(p,x)),p0,bounds=([0,0,xl,R/200],[1,1,xh,2*R]),loss="soft_l1",f_scale=0.02)
            except Exception: continue
            c=(w*(y-logi(f.x,x))**2).sum()
            if best is None or c<best[0]: best=(c,f.x)
    if best is None: return None
    c,p=best;gx=np.linspace(x.min(),x.max(),400);cu=logi(p,gx);dd=np.gradient(cu,gx);dm=cu[-1]-cu[0]
    conc=np.abs(dd).max()*R/max(abs(dm),1e-9);r2u=1-c/tot;snru=abs(p[1]-p[0])/max(np.sqrt(c/w.sum()),1e-9)
    return conc,r2u,snru
def classify(df,mode):
    N=len(df);nal=df.n.values.astype(float);cl=np.cumsum(nal)
    iL=int(min(np.searchsorted(cl,MINA),N-1));iR=int(min(np.searchsorted(np.cumsum(nal[::-1]),MINA),N-1))
    x=df.index.values.astype(float);y=(df.m/df.c).values
    w={"unw":np.ones(N),"n":nal/nal.mean(),"sqrtn":np.sqrt(nal)/np.sqrt(nal).mean()}[mode]
    if N<4: return "too_few_lengths",np.nan,np.nan,np.nan
    if N<2*MS+2:
        ym=np.average(y,weights=w);tot=(w*(y-ym)**2).sum();R=x.max()-x.min()
        co=np.polyfit(x,y,1,w=np.sqrt(w));sl=(w*(y-np.polyval(co,x))**2).sum();bs=None
        for i in range(1,N):
            if cl[i-1]<MINA or cl[-1]-cl[i-1]<MINA: continue
            m1=np.average(y[:i],weights=w[:i]);m2=np.average(y[i:],weights=w[i:])
            sse=(w[:i]*(y[:i]-m1)**2).sum()+(w[i:]*(y[i:]-m2)**2).sum()
            if bs is None or sse<bs[0]: bs=(sse,i,m1,m2)
        bic=lambda sse,k: N*np.log(sse/N+1e-12)+k*np.log(N)
        stepbest=bs is not None and bic(bs[0],3)<bic(sl,2)-2
        sse=bs[0] if stepbest else sl
        r2=1-sse/max(tot,1e-12);rms=max(np.sqrt(sse/w.sum()),1e-9)
        eff=abs(bs[3]-bs[2]) if stepbest else abs(co[0])*R
        snr=eff/rms;ok=(r2>=0.5) and (snr>=3)
        return ("step_off" if ok and stepbest else ("graded" if ok else "unclassified")),np.nan,r2,snr
    r=fit(x,y,w,N,iL,iR)
    if r is None: return "fit_failed",np.nan,np.nan,np.nan
    conc,r2u,snru=r;ok=(r2u>=0.5) and (snru>=3)
    return ("step_off" if ok and conc>=4 else ("graded" if ok else "unclassified")),conc,r2u,snru
cur=pd.read_csv(HERE+"outputs/cpg_all/susie_f2_final_scored_INTERNAL.csv")[["idx","label","eta2p"]]
rows=[]
for j in cur.idx:
    f=RUN+"lvl_unc/%d.csv"%j
    if not os.path.exists(f): continue
    df=pd.read_csv(f,index_col=0);df=df[df.n>3];d=dict(idx=int(j),nlev=len(df))
    for mode in ("unw","n","sqrtn"):
        c,cc,r2,snr=classify(df,mode);d["cls_"+mode]=c;d["r2_"+mode]=r2;d["snr_"+mode]=snr;d["conc_"+mode]=cc
    rows.append(d)
o=cur.merge(pd.DataFrame(rows),on="idx");o.to_csv(HERE+"outputs/cpg_all/fig2_shape_weighted_INTERNAL.csv",index=False);print("DONE",len(o))
