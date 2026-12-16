# 206 region-based shape labels: the 25 Nov step-off/graded rule (109) unchanged, but the per-allele methylation is the mean over the de novo region [lo,hi] (targets.csv; fallback union of paired AB/BA interval) instead of the 1 kb flank. Weight per allele = number of region CpGs observed (flank version weighted by read coverage). Lengths in repeat units (bp / motif length).
import os,glob,warnings
import numpy as np,pandas as pd
from scipy.optimize import least_squares
warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
RUN=HERE+"outputs/run_2026-12-01/"
SH=int(os.environ.get("MYSHARD","0"));NS=int(os.environ.get("MYNSH","1"));COVMIN=float(os.environ.get("COVMIN","0.25"))
R170=pd.DataFrame({"idx":[]}).set_index("idx")
PS=pd.read_csv("/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pilot/new_methyl/permscan/permscan_new444_all_INTERNAL.csv").drop_duplicates("idx").set_index("idx");P0=PS.reset_index()
TG=pd.DataFrame({"idx":[]}).set_index("idx")
CF=pd.DataFrame({"idx":[]}).set_index("idx")
ids=sorted(pd.read_csv(os.environ.get("ETA_TARGETS","/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pilot/new_methyl/permscan/eta_targets_new_INTERNAL.csv")).idx.astype(int).tolist())[SH::NS]
os.environ["LOCI"]=",".join(map(str,ids));os.environ["STAT"]="wp";os.environ["QTH"]="0.2";os.environ["MINC"]="3";os.environ["NULLSEED"]="0";os.environ["NSH"]="1";os.environ["SHARD"]="0"
src=open(HERE+"170i_region_relaxed.py").read()
pre=src[:src.index("rows=[];store={}")]
pre=pre.replace("exec(cut,globals())","exec(open(\"/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pilot/scripts/new_shim.py\").read(),globals())")
exec(pre)
MS=3;MINA=30
def logi(p,x): return p[0]+(p[1]-p[0])/(1+np.exp(-(x-p[2])/p[3]))
def fit(x,y,N,iL,iR):
    R=x.max()-x.min();gap=np.median(np.diff(x));xl=x[iL]+0.5*gap;xh=x[N-1-iR]-0.5*gap;tot=((y-y.mean())**2).sum();best=None
    if xl>=xh: return None
    for q in np.linspace(0.1,0.9,7):
        for sc in (0.03,0.1,0.3):
            p0=[y[:iL+1].mean(),y[N-1-iR:].mean(),xl+q*(xh-xl),max(sc*R,R/200)]
            try: f=least_squares(lambda p:(y-logi(p,x)),p0,bounds=([0,0,xl,R/200],[1,1,xh,2*R]),loss="soft_l1",f_scale=0.02)
            except Exception: continue
            c=((y-logi(f.x,x))**2).sum()
            if best is None or c<best[0]: best=(c,f.x)
    if best is None: return None
    c,p=best;gx=np.linspace(x.min(),x.max(),400);cu=logi(p,gx);dd=np.gradient(cu,gx);dm=cu[-1]-cu[0]
    conc=np.abs(dd).max()*R/max(abs(dm),1e-9);r2u=1-c/tot;snru=abs(p[1]-p[0])/max(np.sqrt(c/N),1e-9)
    return conc,r2u,snru
def one_(j):
    d=dict(idx=j)
    ix,X,Y=b.build_XY(j)
    if len(ix)<100: d["cls"]="no_data";return d
    uh,up,f,hg,isal=matrix(j)
    pos={int(p):i for i,p in enumerate(ix)};Pn=(uh//2).astype(int);Hn=(uh%2).astype(int)
    kp=np.array([int(p) in pos for p in Pn])&(hg>=0)
    if kp.sum()<100: d["cls"]="no_data";return d
    rl=int(bed[j][2])-int(bed[j][1]);cs_=(up>=-1000)&(up<=rl+1000)&((up<0)|(up>rl))
    f=f[kp][:,cs_];upf=up[cs_];Pk=Pn[kp];Hk=Hn[kp]
    L=np.array([X[pos[int(p)],h] for p,h in zip(Pk,Hk)],float)
    gp=int(bed[j][1])+upf.astype(np.int64)
    lo=int(bed[j][1])+float(PS.loc[j,"lo"]);hi=int(bed[j][1])+float(PS.loc[j,"hi"]);d["reg_src"]="permscan"
    d["lo"]=lo;d["hi"]=hi
    mk=(gp>=lo)&(gp<=hi);d["ncpg_reg"]=int(mk.sum())
    if mk.sum()<1: d["cls"]="no_region_cpg";return d
    sub=f[:,mk];cnt=np.isfinite(sub).sum(1);ok=cnt>=np.ceil(COVMIN*sub.shape[1])
    mf=np.where(ok,np.nanmean(np.where(np.isfinite(sub),sub,np.nan),1),np.nan)
    mlen=len(bed[j][3].split("MOTIFS=")[1].split(";")[0].split(",")[0])
    ratio=np.nanmedian(L)/max(rl,1);d["Lmed_over_rl"]=float(ratio)
    ln=L/mlen if ratio>0.3 else L.copy();d["bp_to_units"]=bool(ratio>0.3)
    k=np.isfinite(ln)&np.isfinite(mf);ln,mf,cc=ln[k],mf[k],np.maximum(cnt[k],1)
    d["nhap_used"]=int(k.sum())
    lv=np.round(ln).astype(int);df=pd.DataFrame({"l":lv,"m":mf*cc,"c":cc,"n":1}).groupby("l").sum();df=df[df.n>=3]
    _k=np.isin(lv,df.index.values);_y=mf[_k];_w=cc[_k].astype(float);_l=lv[_k]
    if _k.sum()>=20:
        _m=np.average(_y,weights=_w);_sst=float((_w*(_y-_m)**2).sum())
        _g=pd.DataFrame({"l":_l,"w":_w,"wy":_w*_y}).groupby("l").sum();_gm=_g.wy/_g.w
        d["eta2p"]=float((_g.w*(_gm-_m)**2).sum()/_sst) if _sst>0 else float("nan");d["n_len_e"]=len(_g);d["n_al_e"]=int(_k.sum())
    else: d["eta2p"]=float("nan")
    if _k.sum()>=20 and _sst>0:
        _c=np.unique(_l,return_inverse=True)[1];_K=_c.max()+1;_rng=np.random.default_rng(12345+int(j));_wy=_w*_y;_ex=0;_nl=[]
        for _p in range(1000):
            _cp=_rng.permutation(_c);_sw=np.bincount(_cp,_w,_K);_swy=np.bincount(_cp,_wy,_K)
            _e=float((_sw*(_swy/np.maximum(_sw,1e-12)-_m)**2).sum()/_sst);_nl.append(_e);_ex+=(_e>=d["eta2p"])
        _nl=np.array(_nl);d["eta_p"]=(1+_ex)/1001.0;d["eta_nullmean"]=float(_nl.mean());d["eta_null95"]=float(np.quantile(_nl,0.95))
    d["cls"]="eta_only";return d
    N=len(df);d["n_len"]=N
    nal=df.n.values.astype(float);cl=np.cumsum(nal)
    iL=int(min(np.searchsorted(cl,MINA),N-1));iR=int(min(np.searchsorted(np.cumsum(nal[::-1]),MINA),N-1))
    if N<4: d["cls"]="too_few_lengths";return d
    if N<2*MS+2:
        x=df.index.values.astype(float);y=(df.m/df.c).values;tot=((y-y.mean())**2).sum();R=x.max()-x.min()
        co=np.polyfit(x,y,1);sl=((y-np.polyval(co,x))**2).sum()
        bs=None
        for i in range(1,N):
            if cl[i-1]<MINA or cl[-1]-cl[i-1]<MINA: continue
            sse=((y[:i]-y[:i].mean())**2).sum()+((y[i:]-y[i:].mean())**2).sum()
            if bs is None or sse<bs[0]: bs=(sse,i)
        bic=lambda sse,k: N*np.log(sse/N+1e-12)+k*np.log(N)
        stepbest=bs is not None and bic(bs[0],3)<bic(sl,2)-2
        sse=bs[0] if stepbest else sl
        r2=1-sse/max(tot,1e-12);rms=max(np.sqrt(sse/N),1e-9)
        eff=abs(y[bs[1]:].mean()-y[:bs[1]].mean()) if stepbest else abs(co[0])*R
        snr=eff/rms;okk=(r2>=0.5) and (snr>=3)
        d.update(lowres=True,r2u=r2,snru=snr,cls=("step_off" if okk and stepbest else ("graded" if okk else "unclassified")));return d
    x=df.index.values.astype(float);y=(df.m/df.c).values
    r=fit(x,y,N,iL,iR)
    if r is None: d["cls"]="fit_failed";return d
    conc,r2u,snru=r;okk=(r2u>=0.5) and (snru>=3)
    d.update(conc=conc,r2u=r2u,snru=snru,cls=("step_off" if okk and conc>=4 else ("graded" if okk else "unclassified")));return d
rows=[]
for j in ids:
    try: d=one_(j)
    except Exception as e: d=dict(idx=j,cls="err",note=str(e)[:90])
    rows.append(d);pd.DataFrame(rows).to_csv("/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pilot/new_methyl/permscan/eta226n_new_s%d_INTERNAL.csv"%SH,index=False);print(len(rows),len(ids),flush=True)
print("DONE",flush=True)
