"""324 (fixed margin 0.2, frozen 2026-12-09; otherwise as 323): residual-based outlier calls (frozen rule). Region as 320. Trend = Huber-IRLS quadratic of s on length (central 95%).
Outlier = |resid| > max(4*MADscale, 0.15). Per locus: tail-vs-body Fisher at top 5% and 1% of length (one-sided), per direction."""
import os,sys,numpy as np,pandas as pd
from scipy.stats import fisher_exact
src=open("312_fig3_examples.py").read();src=src[:src.index("from matplotlib.colors")];exec(src)
K4,FLOOR=4.0,0.15
J=pd.read_csv(CA+"jadhav_route_M_check_INTERNAL.csv");J=J[J.idx.notna()];jid=sorted(set(J.idx.astype(int)))
en2=pd.read_csv(CA+"enrich135_all_INTERNAL.csv");rng2=np.random.default_rng(7);neg=[int(i) for i in rng2.choice(en2[(en2.bh>0.5)].idx.values,60,replace=False)]
def huber(x,y,deg=2):
    X=np.vander((x-x.mean())/(x.std()+1e-9),deg+1);w=np.ones(len(y))
    for _ in range(15):
        bt=np.linalg.lstsq(X*w[:,None]**0.5,y*w**0.5,rcond=None)[0];r=y-X@bt;sc=1.4826*np.median(np.abs(r-np.median(r)))+1e-6
        u=np.abs(r)/(1.345*sc);w=np.where(u<=1,1.0,1.0/u)
    return X@bt,r,sc
def run(j):
    kc=K[K.idx==j]
    if len(kc)<5: return None
    uh,up,f,hg,isal=matrix(j);ix,X,Y=b.build_XY(j)
    L={}
    for k,p in enumerate(ix):
        for h in (0,1): L[int(p)*2+h]=X[k,h]
    g=int(kc.grp.mode()[0]);kg=kc[kc.grp==g];cf=np.array([((kg.start.values<=u_)&(kg.end.values>=u_)).mean() for u_ in up]);inr=np.where(cf>=0.5)[0]
    if len(inr)<5:
        w5=np.convolve(cf,np.ones(5),"valid");s0=int(np.argmax(w5));inr=np.arange(s0,s0+5)
    inr=np.arange(inr.min(),inr.max()+1)
    obs=np.isfinite(f[:,inr]).mean(1);s=np.where(obs>=0.6,np.nanmean(f[:,inr],axis=1),np.nan)
    ln=np.array([L.get(int(h),np.nan) for h in uh]);pe=uh//2
    ok=np.isfinite(s)&np.isfinite(ln)&(ln>0)
    if ok.sum()<200: return None
    s,ln,pe=s[ok],ln[ok],pe[ok];n=len(s)
    lo,hi=np.quantile(ln,[0.025,0.975]);c=(ln>=lo)&(ln<=hi)
    if c.sum()<100: return None
    mu=ln[c].mean();sd=ln[c].std()+1e-9
    _,_,sc=huber(ln[c],s[c])
    X0=np.vander((ln[c]-mu)/sd,3);bt=np.linalg.lstsq(X0,s[c],rcond=None)[0]
    # refit robustly on central, predict all (clip length to central range for extrapolation)
    fit_c,_,sc=huber(ln[c],s[c]);
    Xc=np.vander((ln[c]-ln[c].mean())/(ln[c].std()+1e-9),3);w=np.ones(c.sum())
    for _ in range(15):
        bt=np.linalg.lstsq(Xc*w[:,None]**0.5,s[c]*w**0.5,rcond=None)[0];r=s[c]-Xc@bt;sc=1.4826*np.median(np.abs(r-np.median(r)))+1e-6;u=np.abs(r)/(1.345*sc);w=np.where(u<=1,1.0,1.0/u)
    lc=np.clip(ln,lo,hi);pred=np.vander((lc-ln[c].mean())/(ln[c].std()+1e-9),3)@bt
    res=s-pred;th=0.2
    out={"idx":j,"n":n,"scale":round(sc,3),"thr":round(th,3)}
    for nm,msk in (("gain",res>th),("loss",res<-th)):
        k=int(msk.sum());out[nm+"_k"]=k;out[nm+"_frac"]=round(k/n,4);out[nm+"_pers"]=len(set(pe[msk]))
        for q in (0.95,0.99):
            t=ln>=np.quantile(ln,q);a=int((msk&t).sum());bb=int((msk&~t).sum());cc=int((~msk&t).sum());d=int((~msk&~t).sum())
            out[nm+"_tail%g"%q]=a;out[nm+"_p%g"%q]=round(fisher_exact([[a,bb],[cc,d]],alternative="greater")[1],6)
    return out
if __name__=="__main__" or True:
    rows=[]
    for tag,lst in (("jadhav",jid),("neg",neg)):
        for j in lst:
            try: r=run(j)
            except Exception as e: r=None;print("ERR",j,repr(e)[:80])
            if r: r["set"]=tag;rows.append(r)
    pd.DataFrame(rows).to_csv(CA+"residfix_proto_INTERNAL.csv",index=False);print("DONE",len(rows))
