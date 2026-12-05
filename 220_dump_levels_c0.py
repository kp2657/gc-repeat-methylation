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
ids=[3, 13, 63, 70, 93, 114, 130, 152, 180, 192, 214, 247, 292, 302, 315, 343, 356, 390, 438, 455, 477, 489, 510, 531, 544, 583, 610, 627, 666, 686, 714, 732, 749, 762, 771, 802, 819, 848, 867, 892, 927, 978, 996, 1016, 1029, 1043, 1060, 1070, 1081, 1098, 1102, 1116, 1124, 1134, 1153, 1181, 1196, 1215, 1228, 1250, 1264, 1284, 1305, 1347, 1389, 1414, 1433, 1441, 1463, 1484, 1496, 1520, 1538, 1552, 1588, 1604, 1614, 1639, 1648, 1691, 1722, 1731, 1749, 1760, 1784, 1797, 1823, 1837, 1851, 1856, 1893, 1901, 1914, 1927, 1941, 1972, 2006, 2030, 2040, 2059, 2077, 2125, 2143, 2192, 2225, 2240, 2254, 2269, 2277, 2293, 2315, 2332, 2363, 2373, 2409, 2437, 2455, 2463, 2481, 2495, 2504, 2531, 2548, 2566, 2581, 2603, 2613, 2627, 2642, 2667, 2679, 2725, 2744, 2767, 2798, 2809, 2822, 2848, 2894, 2952, 2965, 2977, 3007, 3016, 3046, 3067, 3084, 3094, 3105, 3133, 3141, 3150, 3165, 3200, 3211, 3229, 3249, 3264, 3296, 3332, 3350, 3366, 3398, 3411, 3425, 3456, 3485, 3517, 3584, 3603, 3620, 3638, 3656, 3667, 3700, 3735, 3751, 3768, 3779, 3806, 3822, 3847, 3854, 3877, 3890, 3930, 3942, 3967, 3996, 4014, 4031, 4051, 4061, 4091, 4127, 4157, 4175, 4197, 4218, 4237, 4244, 4253, 4258, 4270, 4276, 4288, 4300, 4307, 4332, 4341, 4355, 4378, 4422, 4441, 4459, 4479, 4497, 4525, 4530, 4546, 4585, 4610, 4639, 4653, 4677, 4698, 4715, 4743, 4771, 4799, 4820, 4831, 4843, 4855, 4864, 4880, 4889, 4894, 4908, 4919, 4941, 4966, 5003, 5015, 5049, 5069, 5106, 5125, 5153, 5185, 5208, 5235, 5256, 5289, 5327, 5342, 5363, 5382, 5395, 5425, 5441, 5462, 5483, 5507, 5516, 5540, 5577, 5608, 5635, 5652, 5661, 5686, 5722, 5743, 5761, 5791, 5802, 5813, 5842, 5847, 5856, 5877, 5902, 5926, 5966, 5983, 6000, 6023, 6046, 6074, 6087, 6095, 6122, 6140, 6159, 6181, 6201, 6214, 6237, 6252, 6295, 6310, 6318, 6331, 6343, 6359, 6378, 6393, 6425, 6449, 6459, 6471, 6487, 6507, 6519, 6527, 6540, 6555, 6569, 6579, 6590, 6607, 6616, 6627, 6636, 6675, 6723, 6745, 6766, 6792, 6816, 6835, 6866, 6902, 6948, 6974, 7010, 7024, 7061, 7078, 7090, 7105, 7138, 7160, 7186, 7207, 7221, 7229, 7247, 7272, 7289, 7335, 7355, 7372, 7411, 7472, 7492, 7500, 7530, 7564, 7573, 7609, 7634, 7652, 7669, 7698, 7702, 7713, 7728, 7757, 7777, 7785, 7791, 7810, 7856, 7864, 7898, 7927, 7959, 7978, 8001, 8028, 8040, 8052, 8103, 8112, 8146, 8161, 8182, 8219, 8250, 8267, 8285, 8297, 8314, 8333, 8350, 8384, 8394, 8421, 8443, 8460, 8469, 8488, 8503, 8532, 8550, 8577, 8587, 8603, 8629, 8657, 8670, 8679, 8703, 8732, 8746, 8756, 8766, 8783, 8797, 8805, 8815, 8826, 8840, 8849, 8873, 8906, 8943, 8961, 8970, 9010, 9016, 9069, 9087, 9121, 9132, 9145, 9163, 9218, 9230, 9248, 9265, 9275, 9290, 9311, 9327, 9359, 9394, 9405, 9425, 9440, 9450, 9474, 9483, 9516, 9541, 9552, 9573, 9582, 9606, 9625, 9667, 9706, 9720, 9747, 9761, 9772, 9806, 9828, 9837, 9877, 9901, 9919, 9932, 9937, 9947, 9962, 9974, 9981, 10016, 10045, 10095, 10118, 10140, 10157, 10168, 10187, 10196, 10202, 10212, 10224, 10231, 10245, 10259, 10293, 10326, 10359, 10381, 10405, 10442, 10462, 10491, 10522, 10557, 10588, 10604, 10649, 10676, 10684, 10702, 10721, 10739, 10755, 10777, 10809, 10821, 10832, 10850, 10859, 10890, 10898, 10916, 10953, 10967, 10986, 11010, 11041, 11052, 11086, 11113, 11125, 11160, 11165, 11190, 11221, 11233, 11243, 11267, 11275, 11294, 11306, 11328, 11338, 11355, 11369, 11388, 11396, 11426, 11462, 11475, 11505, 11543, 11559, 11570, 11583, 11590, 11604, 11628, 11644, 11653, 11661, 11666, 11682, 11690, 11714, 11734, 11808, 11835, 11892, 11957, 11971, 12005, 12021]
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
pd.DataFrame(rows_).to_csv(RUN+"edgestep220_c0_INTERNAL.csv",index=False)
import pickle;pickle.dump({j:STASH[j] for j in STASH},open(RUN+"stash220_c0_INTERNAL.pkl","wb"));print("DONE",len(rows_))
