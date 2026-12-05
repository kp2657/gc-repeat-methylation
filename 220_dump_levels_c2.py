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
ids=[10, 34, 67, 86, 103, 122, 147, 161, 189, 207, 241, 265, 298, 307, 334, 347, 381, 405, 440, 459, 486, 503, 519, 536, 565, 590, 618, 651, 676, 690, 722, 740, 757, 767, 793, 811, 831, 858, 881, 903, 971, 984, 1001, 1019, 1033, 1050, 1064, 1075, 1087, 1100, 1106, 1120, 1131, 1147, 1171, 1188, 1210, 1223, 1242, 1259, 1275, 1301, 1339, 1374, 1409, 1430, 1437, 1454, 1470, 1488, 1504, 1528, 1548, 1567, 1598, 1609, 1620, 1644, 1662, 1703, 1725, 1737, 1755, 1775, 1792, 1821, 1829, 1842, 1854, 1870, 1898, 1907, 1919, 1932, 1963, 1977, 2016, 2034, 2057, 2070, 2092, 2133, 2181, 2207, 2230, 2243, 2263, 2274, 2290, 2304, 2325, 2356, 2368, 2386, 2432, 2440, 2457, 2466, 2488, 2500, 2514, 2535, 2558, 2568, 2587, 2609, 2623, 2639, 2663, 2669, 2699, 2734, 2751, 2792, 2804, 2817, 2831, 2883, 2921, 2956, 2971, 2993, 3011, 3028, 3065, 3072, 3092, 3098, 3118, 3138, 3145, 3158, 3193, 3205, 3227, 3239, 3260, 3278, 3318, 3336, 3356, 3375, 3406, 3413, 3453, 3474, 3503, 3571, 3595, 3607, 3632, 3647, 3658, 3692, 3722, 3743, 3758, 3776, 3785, 3816, 3838, 3851, 3864, 3879, 3901, 3934, 3947, 3979, 4005, 4028, 4049, 4055, 4081, 4121, 4135, 4165, 4187, 4201, 4229, 4242, 4251, 4256, 4261, 4273, 4280, 4298, 4303, 4330, 4335, 4346, 4370, 4407, 4432, 4453, 4474, 4491, 4509, 4527, 4539, 4580, 4592, 4623, 4646, 4673, 4684, 4712, 4734, 4759, 4791, 4803, 4826, 4840, 4850, 4860, 4878, 4882, 4892, 4903, 4912, 4932, 4953, 4992, 5012, 5035, 5067, 5085, 5111, 5141, 5176, 5198, 5219, 5245, 5278, 5309, 5333, 5352, 5378, 5386, 5409, 5431, 5458, 5474, 5494, 5513, 5534, 5557, 5600, 5617, 5650, 5654, 5668, 5719, 5738, 5745, 5765, 5794, 5808, 5826, 5844, 5854, 5861, 5891, 5916, 5940, 5969, 5995, 6011, 6034, 6064, 6077, 6093, 6108, 6138, 6154, 6165, 6191, 6210, 6220, 6247, 6261, 6308, 6315, 6325, 6333, 6351, 6372, 6389, 6411, 6432, 6457, 6464, 6474, 6495, 6515, 6525, 6538, 6549, 6558, 6572, 6586, 6600, 6611, 6624, 6630, 6662, 6712, 6737, 6760, 6768, 6801, 6822, 6838, 6871, 6940, 6957, 6996, 7020, 7035, 7070, 7083, 7096, 7125, 7150, 7180, 7199, 7217, 7225, 7233, 7256, 7284, 7326, 7346, 7365, 7401, 7434, 7488, 7494, 7511, 7554, 7571, 7582, 7623, 7639, 7662, 7681, 7700, 7705, 7720, 7740, 7765, 7780, 7789, 7806, 7824, 7858, 7889, 7911, 7939, 7973, 7990, 8022, 8030, 8047, 8069, 8107, 8136, 8152, 8173, 8209, 8226, 8261, 8277, 8293, 8305, 8329, 8346, 8356, 8386, 8407, 8433, 8453, 8466, 8474, 8495, 8510, 8540, 8566, 8581, 8595, 8616, 8633, 8667, 8673, 8694, 8712, 8736, 8752, 8759, 8776, 8786, 8802, 8811, 8821, 8835, 8843, 8853, 8897, 8919, 8952, 8964, 8998, 9012, 9027, 9081, 9110, 9130, 9140, 9160, 9169, 9221, 9242, 9257, 9273, 9278, 9298, 9323, 9357, 9373, 9403, 9409, 9432, 9444, 9469, 9476, 9500, 9534, 9544, 9568, 9575, 9586, 9612, 9662, 9685, 9711, 9740, 9752, 9765, 9784, 9816, 9831, 9859, 9883, 9909, 9929, 9934, 9942, 9954, 9967, 9978, 9988, 10021, 10077, 10102, 10130, 10146, 10160, 10174, 10189, 10199, 10210, 10220, 10227, 10241, 10252, 10262, 10298, 10335, 10366, 10394, 10431, 10446, 10474, 10510, 10551, 10581, 10595, 10633, 10673, 10682, 10691, 10709, 10732, 10744, 10758, 10787, 10814, 10825, 10841, 10855, 10869, 10896, 10903, 10922, 10963, 10974, 11002, 11019, 11043, 11068, 11106, 11118, 11154, 11162, 11176, 11200, 11231, 11238, 11251, 11270, 11283, 11304, 11315, 11331, 11353, 11359, 11372, 11390, 11409, 11440, 11468, 11484, 11533, 11550, 11562, 11579, 11587, 11596, 11616, 11642, 11647, 11657, 11664, 11671, 11684, 11692, 11720, 11770, 11828, 11869, 11908, 11963, 11996, 12012]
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
pd.DataFrame(rows_).to_csv(RUN+"edgestep220_c2_INTERNAL.csv",index=False)
import pickle;pickle.dump({j:STASH[j] for j in STASH},open(RUN+"stash220_c2_INTERNAL.pkl","wb"));print("DONE",len(rows_))
