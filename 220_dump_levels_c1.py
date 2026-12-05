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
ids=[8, 17, 64, 73, 94, 115, 139, 156, 182, 194, 227, 264, 294, 306, 323, 345, 364, 402, 439, 456, 481, 500, 514, 532, 549, 588, 611, 650, 667, 687, 720, 733, 753, 764, 791, 806, 825, 857, 873, 899, 955, 980, 999, 1017, 1030, 1044, 1062, 1073, 1086, 1099, 1104, 1117, 1128, 1145, 1160, 1187, 1201, 1216, 1240, 1252, 1274, 1293, 1319, 1348, 1400, 1418, 1434, 1444, 1464, 1485, 1500, 1525, 1544, 1554, 1597, 1608, 1615, 1643, 1653, 1701, 1723, 1732, 1753, 1770, 1790, 1802, 1826, 1840, 1853, 1869, 1894, 1905, 1916, 1929, 1946, 1973, 2011, 2033, 2047, 2069, 2082, 2127, 2156, 2198, 2228, 2242, 2262, 2273, 2285, 2298, 2323, 2347, 2364, 2382, 2430, 2438, 2456, 2465, 2487, 2497, 2508, 2532, 2552, 2567, 2584, 2606, 2619, 2638, 2655, 2668, 2692, 2727, 2749, 2768, 2802, 2812, 2830, 2850, 2912, 2954, 2968, 2982, 3009, 3017, 3063, 3071, 3085, 3095, 3109, 3136, 3142, 3152, 3187, 3203, 3224, 3238, 3250, 3271, 3305, 3333, 3353, 3372, 3401, 3412, 3449, 3462, 3492, 3556, 3594, 3604, 3631, 3639, 3657, 3673, 3709, 3736, 3755, 3773, 3784, 3813, 3828, 3850, 3861, 3878, 3900, 3932, 3945, 3978, 3997, 4027, 4045, 4054, 4068, 4107, 4129, 4160, 4183, 4198, 4222, 4239, 4246, 4255, 4260, 4271, 4277, 4297, 4302, 4312, 4333, 4343, 4359, 4403, 4427, 4449, 4460, 4482, 4504, 4526, 4535, 4573, 4590, 4620, 4644, 4671, 4678, 4700, 4731, 4744, 4772, 4802, 4825, 4832, 4849, 4859, 4869, 4881, 4891, 4896, 4911, 4920, 4942, 4982, 5008, 5028, 5054, 5070, 5109, 5139, 5158, 5187, 5213, 5239, 5259, 5308, 5332, 5344, 5372, 5384, 5408, 5426, 5455, 5467, 5490, 5509, 5529, 5548, 5582, 5613, 5649, 5653, 5665, 5710, 5724, 5744, 5762, 5792, 5805, 5821, 5843, 5851, 5858, 5880, 5913, 5938, 5968, 5994, 6001, 6024, 6049, 6075, 6088, 6100, 6128, 6153, 6164, 6184, 6207, 6215, 6240, 6257, 6302, 6314, 6324, 6332, 6348, 6370, 6385, 6396, 6426, 6456, 6463, 6473, 6492, 6508, 6520, 6533, 6543, 6556, 6571, 6580, 6599, 6608, 6623, 6629, 6643, 6682, 6724, 6753, 6767, 6793, 6819, 6837, 6868, 6912, 6954, 6982, 7015, 7029, 7062, 7079, 7095, 7121, 7143, 7177, 7191, 7216, 7223, 7232, 7248, 7274, 7313, 7338, 7358, 7374, 7426, 7485, 7493, 7508, 7540, 7568, 7581, 7619, 7637, 7655, 7680, 7699, 7703, 7716, 7732, 7762, 7779, 7788, 7792, 7820, 7857, 7888, 7903, 7937, 7962, 7987, 8009, 8029, 8044, 8061, 8104, 8124, 8151, 8166, 8186, 8221, 8254, 8273, 8288, 8303, 8323, 8343, 8354, 8385, 8401, 8428, 8450, 8465, 8472, 8492, 8508, 8539, 8561, 8579, 8588, 8604, 8630, 8659, 8671, 8689, 8707, 8733, 8748, 8758, 8768, 8785, 8799, 8809, 8819, 8827, 8842, 8850, 8896, 8908, 8946, 8963, 8995, 9011, 9020, 9079, 9088, 9125, 9137, 9153, 9168, 9220, 9232, 9253, 9270, 9276, 9296, 9312, 9331, 9365, 9401, 9407, 9426, 9443, 9456, 9475, 9496, 9529, 9542, 9567, 9574, 9584, 9608, 9635, 9669, 9707, 9733, 9749, 9764, 9783, 9814, 9829, 9853, 9878, 9908, 9926, 9933, 9938, 9951, 9965, 9977, 9984, 10018, 10046, 10100, 10125, 10144, 10159, 10171, 10188, 10197, 10209, 10217, 10226, 10233, 10250, 10261, 10294, 10333, 10364, 10383, 10418, 10445, 10463, 10495, 10527, 10576, 10592, 10631, 10664, 10677, 10688, 10705, 10730, 10740, 10756, 10781, 10811, 10822, 10836, 10851, 10868, 10895, 10899, 10920, 10960, 10972, 10988, 11016, 11042, 11056, 11094, 11114, 11134, 11161, 11170, 11191, 11223, 11234, 11250, 11269, 11279, 11295, 11312, 11329, 11349, 11356, 11371, 11389, 11397, 11431, 11467, 11478, 11522, 11547, 11561, 11578, 11584, 11595, 11605, 11639, 11646, 11654, 11663, 11669, 11683, 11691, 11718, 11741, 11815, 11862, 11906, 11962, 11992, 12008]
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
pd.DataFrame(rows_).to_csv(RUN+"edgestep220_c1_INTERNAL.csv",index=False)
import pickle;pickle.dump({j:STASH[j] for j in STASH},open(RUN+"stash220_c1_INTERNAL.pkl","wb"));print("DONE",len(rows_))
