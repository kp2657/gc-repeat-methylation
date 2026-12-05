
import pandas as pd,numpy as np,os,pickle,glob,sys
P=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
O=P+"outputs/";R=O+"run_2026-12-01/"
CH=int(os.environ.get("CH","0"));NCH=int(os.environ.get("NCH","4"));B=int(os.environ.get("B","100"))
ids=set(pd.read_csv(R+"shape224_joined_INTERNAL.csv").idx.astype(int))
rng0=np.random.default_rng(11+CH)
MG=np.linspace(-0.1,1.1,25);WG=np.array([0.01,0.02,0.05,0.1,0.2,0.35,0.6,1.0,2.0]);SG=np.array([0.05,0.1,0.2,0.35])
KG=4.39/WG
def grid_logistic(x):
    S=1/(1+np.exp(-KG[None,:,None]*(x[None,None,:]-MG[:,None,None])))
    return S.reshape(-1,len(x))
def grid_bump(x):
    G=np.exp(-(x[None,None,:]-MG[:,None,None])**2/(2*SG[None,:,None]**2))
    return G.reshape(-1,len(x))
def ls2(A,Bm,n,s1,s2,tot_s2):
    # model f=a*A+b*Bm ; rows=combos; A,Bm: (C,lev); n,s1: (lev,)
    Saa=(A*A*n).sum(1);Sab=(A*Bm*n).sum(1);Sbb=(Bm*Bm*n).sum(1)
    Sa=(A*s1).sum(1);Sb=(Bm*s1).sum(1)
    det=Saa*Sbb-Sab**2;det=np.where(np.abs(det)<1e-9,np.nan,det)
    a=(Sa*Sbb-Sb*Sab)/det;b=(Sb*Saa-Sa*Sab)/det
    sse=tot_s2-(a*Sa+b*Sb)
    return sse,a,b
def fit_both(n,s1,s2,GL,GB):
    tot=s2.sum()
    one=np.ones(len(n))
    sseL,lo,hi=ls2(1-GL,GL,n,s1,s2,tot)
    iL=np.nanargmin(sseL)
    N=n.sum();flat=tot-(s1.sum()**2)/N
    # bump: f=base*1+amp*g -> use A=1,B=g
    sseB,ba,am=ls2(np.ones_like(GB),GB,n,s1,s2,tot)
    iB=np.nanargmin(sseB)
    mL,wL=MG[iL//len(WG)],WG[iL%len(WG)]
    mB,sB=MG[iB//len(SG)],SG[iB%len(SG)]
    return dict(sseL=sseL[iL],lo=lo[iL],hi=hi[iL],mL=mL,wL=wL,sseB=sseB[iB],base=ba[iB],amp=am[iB],mB=mB,sB=sB,flat=flat)
rows=[];files=sorted(glob.glob(O+"cpg_all/reg170i_all_s*_alleles_INTERNAL.pkl"))
for fi,p in enumerate(files):
    if fi%NCH!=CH: continue
    D=pickle.load(open(p,"rb"))
    for j in D:
        if int(j) not in ids: continue
        d=D[j];L=np.asarray(d["L"],float);y=np.asarray(d["rm"],float);hap=np.asarray(d["hap"]);ok=~np.isnan(y)
        L=L[ok];y=y[ok];per=(hap[ok]//2)
        u,lev=np.unique(L,return_inverse=True)
        if len(u)<2: continue
        q1,q9=np.quantile(L,[0.01,0.99])
        if q9-q1<=0: q1,q9=L.min(),L.max()
        x=(u-q1)/(q9-q1)
        GL=grid_logistic(x);GB=grid_bump(x)
        pu,pi=np.unique(per,return_inverse=True);Pn=len(pu)
        def stats(w):
            ww=w[pi];n=np.bincount(lev,weights=ww,minlength=len(u));s1=np.bincount(lev,weights=ww*y,minlength=len(u));s2=np.bincount(lev,weights=ww*y*y,minlength=len(u))
            return n,s1,s2
        n,s1,s2=stats(np.ones(Pn))
        pt=fit_both(n,s1,s2,GL,GB)
        bw=[];bB=[];bamp=[];blo=[];bhi=[]
        for b in range(B):
            w=np.bincount(rng0.integers(0,Pn,Pn),minlength=Pn).astype(float)
            nb,s1b,s2b=stats(w)
            if (nb>0).sum()<2: continue
            r=fit_both(nb,s1b,s2b,GL,GB)
            bw.append(r["wL"]);bB.append(r["sseB"]<=0.75*r["sseL"] and abs(r["amp"])>=0.15);bamp.append(r["amp"]);blo.append(r["lo"]);bhi.append(r["hi"])
        bw=np.array(bw)
        ampL=abs(pt["hi"]-pt["lo"])
        # alleles on each side of transition
        xa=((L-q1)/(q9-q1));nl=int((xa<pt["mL"]).sum());nr=int((xa>=pt["mL"]).sum())
        rows.append(dict(idx=int(j),nlev=len(u),nal=len(y),npers=Pn,lo=pt["lo"],hi=pt["hi"],ampL=ampL,mL=pt["mL"],wL=pt["wL"],w05=np.quantile(bw,0.05),w95=np.quantile(bw,0.95),r2L=1-pt["sseL"]/max(pt["flat"],1e-12),r2B=1-pt["sseB"]/max(pt["flat"],1e-12),sse_ratio=pt["sseB"]/max(pt["sseL"],1e-12),amp_bump=pt["amp"],mB=pt["mB"],pbump=float(np.mean(bB)),nleft=nl,nright=nr))
    print("file",fi,flush=True)
pd.DataFrame(rows).to_csv(R+"shape225_c%d_INTERNAL.csv"%CH,index=False)
print("DONE",len(rows),flush=True)
