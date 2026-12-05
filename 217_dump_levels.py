import json
# 206 region-based shape labels: the 25 Nov step-off/graded rule (109) unchanged, but the per-allele methylation is the mean over the de novo region [lo,hi] (targets.csv; fallback union of paired AB/BA interval) instead of the 1 kb flank. Weight per allele = number of region CpGs observed (flank version weighted by read coverage). Lengths in repeat units (bp / motif length).
import os,glob,warnings
import numpy as np,pandas as pd
from scipy.optimize import least_squares
warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
RUN=HERE+"outputs/run_2026-12-01/"
SH=int(os.environ.get("MYSHARD","0"));NS=int(os.environ.get("MYNSH","1"));COVMIN=float(os.environ.get("COVMIN","0.25"))
R170=pd.read_csv(HERE+"outputs/cpg_all/reg170i_all_merged_INTERNAL.csv").drop_duplicates("idx").set_index("idx")
P0=pd.read_csv(RUN+"called170i_idx.csv")
TG=pd.read_csv(HERE+"outputs/cpg_all/region_means/targets.csv").drop_duplicates("idx").set_index("idx")
CF=pd.concat([pd.read_csv(f) for f in glob.glob(HERE+"outputs/**/crossfit_*hits_INTERNAL.csv",recursive=True)]).drop_duplicates("idx").set_index("idx")
STASH={}
ids=[68, 87, 94, 113, 115, 128, 152, 192, 194, 213, 241, 307, 311, 315, 340, 347, 439, 440, 477, 489, 514, 532, 544, 590, 596, 627, 720, 740, 753, 767, 768, 791, 859, 873, 899, 977, 990, 1050, 1062, 1075, 1116, 1117, 1196, 1214, 1216, 1319, 1341, 1430, 1457, 1464, 1471, 1488, 1550, 1568, 1588, 1609, 1653, 1725, 1732, 1747, 1753, 1755, 1826, 1840, 1900, 2016, 2069, 2070, 2263, 2269, 2285, 2325, 2356, 2364, 2440, 2488, 2495, 2500, 2504, 2514, 2531, 2566, 2584, 2587, 2639, 2663, 2669, 2797, 2848, 2884, 2952, 2956, 2961, 3098, 3120, 3138, 3152, 3227, 3238, 3250, 3305, 3357, 3406, 3415, 3511, 3594, 3620, 3667, 3750, 3755, 3784, 3785, 3813, 3828, 3887, 3930, 3934, 3996, 3997, 4014, 4029, 4031, 4045, 4050, 4068, 4129, 4137, 4175, 4213, 4237, 4242, 4246, 4252, 4257, 4258, 4270, 4276, 4297, 4298, 4299, 4303, 4331, 4335, 4378, 4407, 4455, 4504, 4530, 4580, 4677, 4678, 4698, 4792, 4803, 4820, 4825, 4869, 4880, 4881, 4891, 4903, 4911, 4918, 4920, 4953, 4956, 4982, 4994, 5070, 5111, 5235, 5332, 5372, 5382, 5424, 5425, 5431, 5515, 5516, 5534, 5651, 5741, 5765, 5802, 5826, 5842, 5855, 5858, 5875, 5877, 5880, 5955, 5983, 5995, 6023, 6024, 6066, 6077, 6094, 6140, 6158, 6207, 6247, 6318, 6370, 6372, 6449, 6464, 6471, 6473, 6563, 6571, 6579, 6587, 6599, 6623, 6675, 6682, 6768, 6814, 6835, 6902, 7010, 7020, 7097, 7125, 7143, 7160, 7177, 7223, 7233, 7246, 7274, 7365, 7401, 7495, 7619, 7623, 7668, 7701, 7705, 7728, 7757, 7762, 7824, 7856, 7860, 7898, 7903, 7937, 7962, 7974, 8022, 8029, 8040, 8079, 8107, 8110, 8124, 8219, 8254, 8285, 8293, 8303, 8393, 8428, 8466, 8487, 8510, 8581, 8628, 8629, 8630, 8667, 8679, 8728, 8732, 8766, 8768, 8802, 8804, 8826, 8839, 8842, 8849, 8864, 8954, 8961, 9002, 9013, 9020, 9081, 9087, 9088, 9131, 9169, 9220, 9242, 9265, 9274, 9275, 9288, 9296, 9298, 9311, 9325, 9357, 9380, 9403, 9407, 9425, 9436, 9475, 9479, 9500, 9541, 9542, 9551, 9567, 9568, 9573, 9612, 9764, 9765, 9771, 9833, 9837, 9877, 9901, 9915, 9919, 9934, 9942, 9943, 9962, 9965, 10045, 10100, 10118, 10160, 10190, 10197, 10211, 10212, 10217, 10220, 10224, 10229, 10261, 10271, 10333, 10335, 10394, 10403, 10431, 10457, 10522, 10557, 10595, 10600, 10631, 10633, 10702, 10821, 10822, 10832, 10836, 10850, 10877, 10965, 10984, 10986, 11016, 11042, 11077, 11114, 11118, 11134, 11162, 11170, 11189, 11200, 11286, 11305, 11318, 11353, 11369, 11372, 11462, 11468, 11470, 11539, 11562, 11570, 11579, 11587, 11588, 11590, 11603, 11643, 11646, 11654, 11659, 11664, 11665, 11666, 11714, 11718, 11720, 11770, 11783, 11883, 12021]
os.environ["LOCI"]=",".join(map(str,ids));os.environ["STAT"]="wp";os.environ["QTH"]="0.2";os.environ["MINC"]="3";os.environ["NULLSEED"]="0";os.environ["NSH"]="1";os.environ["SHARD"]="0"
src=open(HERE+"170i_region_relaxed.py").read()
pre=src[:src.index("rows=[];store={}")]
exec(pre)
MS=3
def logi(p,x): return p[0]+(p[1]-p[0])/(1+np.exp(-(x-p[2])/p[3]))
def fit(x,y,N):
    R=x.max()-x.min();gap=np.median(np.diff(x));xl=x[MS-1]+0.5*gap;xh=x[N-MS]-0.5*gap;tot=((y-y.mean())**2).sum();best=None
    for q in np.linspace(0.1,0.9,7):
        for sc in (0.03,0.1,0.3):
            p0=[y[:MS].mean(),y[-MS:].mean(),xl+q*(xh-xl),max(sc*R,R/200)]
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
    rr_=R170.loc[j];lo=int(bed[j][1])+float(np.nanmin([rr_.regA_lo,rr_.regB_lo]));hi=int(bed[j][1])+float(np.nanmax([rr_.regA_hi,rr_.regB_hi]));d["reg_src"]="170i"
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
    N=len(df);d["n_len"]=N;STASH[j]=df.copy()
    if N<4: d["cls"]="too_few_lengths";return d
    if N<2*MS+2:
        x=df.index.values.astype(float);y=(df.m/df.c).values;tot=((y-y.mean())**2).sum();R=x.max()-x.min()
        co=np.polyfit(x,y,1);sl=((y-np.polyval(co,x))**2).sum()
        bs=None
        for i in range(2,N-1):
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
    r=fit(x,y,N)
    if r is None: d["cls"]="fit_failed";return d
    conc,r2u,snru=r;okk=(r2u>=0.5) and (snru>=3)
    d.update(conc=conc,r2u=r2u,snru=snru,cls=("step_off" if okk and conc>=4 else ("graded" if okk else "unclassified")));return d
rows_=[]
for j in ids:
    try: one_(j)
    except Exception as e:
        if len(rows_)<3 and not globals().get('_ne',0)>5: print('EXC',j,repr(e)[:120],flush=True);_ne=globals().get('_ne',0)+1
    df=STASH.get(j)
    if df is None or len(df)<4: continue
    x=df.index.values.astype(float);y=(df.m/df.c).values;w=df.n.values.astype(float);W=w.sum()
    mu=(w*y).sum()/W;tot=(w*(y-mu)**2).sum()
    best=None
    for k in range(1,len(y)):
        m1=(w[:k]*y[:k]).sum()/w[:k].sum();m2=(w[k:]*y[k:]).sum()/w[k:].sum()
        sse=(w[:k]*(y[:k]-m1)**2).sum()+(w[k:]*(y[k:]-m2)**2).sum()
        if best is None or sse<best[0]: best=(sse,k,m1,m2,w[:k].sum()/W)
    xm=(w*x).sum()/W;sl=(w*(x-xm)*(y-mu)).sum()/max((w*(x-xm)**2).sum(),1e-12);sse_l=(w*(y-mu-sl*(x-xm))**2).sum()
    sse,k,m1,m2,fs=best
    r2s=1-sse/max(tot,1e-12);r2l=1-sse_l/max(tot,1e-12)
    eff=abs(m2-m1);rms=max(np.sqrt(sse/W),1e-9)
    rows_.append(dict(idx=j,n_len=len(y),cut=k,short_side_levels=k,short_side_share=fs,step=m2-m1,r2_step_w=r2s,r2_lin_w=r2l,snr_step_w=eff/rms))
pd.DataFrame(rows_).to_csv(RUN+"edgestep216_INTERNAL.csv",index=False)
import pickle;pickle.dump({j:STASH[j] for j in STASH},open(RUN+"stash216_INTERNAL.pkl","wb"));print("DONE",len(rows_))
