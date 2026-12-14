"""320 prototype: trend-band outlier calls. Region = CpGs covered by >=50% of the locus' run calls (length-blind proposal).
Per haplotype region mean s. Common lengths = central 95% of haplotype lengths; band = 1st-99th pct of s in length bins, interpolated, edge-trend beyond.
Outlier = s outside band by >= DELTA. Locus passes if outliers <=5% of assessed, >=10, >=3 persons (per direction)."""
import os,sys,numpy as np,pandas as pd
src=open("312_fig3_examples.py").read();src=src[:src.index("from matplotlib.colors")];exec(src)
DELTA=0.3;NB=8
J=pd.read_csv(CA+"jadhav_route_M_check_INTERNAL.csv");J=J[J.idx.notna()];jid=sorted(set(J.idx.astype(int)))
en2=pd.read_csv(CA+"enrich135_all_INTERNAL.csv");rng2=np.random.default_rng(7);neg=[int(i) for i in rng2.choice(en2[(en2.bh>0.5)].idx.values,60,replace=False)]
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
    lo_c,hi_c=np.quantile(ln,[0.025,0.975])
    edges=np.unique(np.quantile(ln[(ln>=lo_c)&(ln<=hi_c)],np.linspace(0,1,NB+1)))
    if len(edges)<3:
        edges=np.array([ln.min()-1,ln.max()+1])
    mid=[];ql=[];qh=[]
    for a,bb in zip(edges[:-1],edges[1:]):
        m_=(ln>=a)&(ln<=bb) if bb==edges[-1] else (ln>=a)&(ln<bb)
        if m_.sum()>=20: mid.append(np.median(ln[m_]));ql.append(np.quantile(s[m_],0.01));qh.append(np.quantile(s[m_],0.99))
    if len(mid)<2: mid=[ln.min(),ln.max()];ql=[np.quantile(s,0.01)]*2;qh=[np.quantile(s,0.99)]*2
    mid=np.array(mid);ql=np.array(ql);qh=np.array(qh)
    def band(v,arr):
        r=np.interp(ln,mid,v)
        sl=(v[-1]-v[-2])/max(mid[-1]-mid[-2],1e-9);r=np.where(ln>mid[-1],v[-1]+sl*(ln-mid[-1]),r)
        sl0=(v[1]-v[0])/max(mid[1]-mid[0],1e-9);r=np.where(ln<mid[0],v[0]+sl0*(ln-mid[0]),r);return np.clip(r,0,1)
    BL=band(ql,None);BH=band(qh,None)
    gain=s>BH+DELTA;loss=s<BL-DELTA;res=dict(idx=j,n=n,ncpg=len(inr),nbins=len(mid))
    tl=ln>=np.quantile(ln,0.99);mg=np.maximum(s-BH,0);ml=np.maximum(BL-s,0)
    res["diag"]="tail n=%d med s tail %.2f body %.2f | bandwidth med %.2f | gain margin>=.1/.2/.3 in tail %.2f/%.2f/%.2f | loss %.2f/%.2f/%.2f | tail-minus-body med %.2f"%(tl.sum(),np.median(s[tl]),np.median(s[~tl]),np.median(BH-BL),(mg[tl]>=.1).mean(),(mg[tl]>=.2).mean(),(mg[tl]>=.3).mean(),(ml[tl]>=.1).mean(),(ml[tl]>=.2).mean(),(ml[tl]>=.3).mean(),np.median(s[tl])-np.median(s[~tl]))
    tail=ln>=np.quantile(ln,0.99)
    for nm,o in (("gain",gain),("loss",loss)):
        k=int(o.sum());pers=len(set(pe[o]));res[nm+"_k"]=k;res[nm+"_persons"]=pers;res[nm+"_frac"]=k/n
        res[nm+"_pass"]=bool(k>=10 and k/n<=0.05 and pers>=3);res[nm+"_tailfrac"]=float(o[tail].mean()) if tail.sum() else np.nan;res[nm+"_bodyfrac"]=float(o[~tail].mean())
    return res
rows=[]
for j in [6921,6922,7365,10317,10318,6547,3658,6315,1409]:
    try: r=run(j)
    except Exception as e: r=dict(idx=j,diag="err "+str(e)[:80])
    if r: print("DIAG",j,r.get("diag"),"| gain_k",r.get("gain_k"),"loss_k",r.get("loss_k"),flush=True)
print("DONE")
