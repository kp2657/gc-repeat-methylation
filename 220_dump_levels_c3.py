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
ids=[11, 56, 68, 87, 113, 128, 151, 175, 190, 213, 245, 276, 299, 311, 340, 355, 389, 416, 445, 462, 487, 506, 523, 542, 568, 596, 620, 660, 681, 711, 724, 746, 759, 768, 796, 814, 841, 859, 883, 904, 977, 990, 1011, 1028, 1042, 1053, 1067, 1079, 1094, 1101, 1115, 1121, 1132, 1148, 1172, 1195, 1214, 1226, 1249, 1263, 1283, 1304, 1341, 1383, 1410, 1431, 1438, 1457, 1471, 1490, 1513, 1533, 1550, 1568, 1603, 1610, 1629, 1645, 1681, 1721, 1729, 1747, 1758, 1778, 1793, 1822, 1836, 1845, 1855, 1873, 1900, 1913, 1923, 1939, 1971, 1983, 2020, 2037, 2058, 2075, 2124, 2141, 2182, 2208, 2232, 2249, 2267, 2276, 2291, 2306, 2328, 2359, 2371, 2395, 2436, 2454, 2462, 2470, 2490, 2502, 2530, 2538, 2560, 2570, 2593, 2611, 2626, 2641, 2666, 2677, 2716, 2742, 2759, 2797, 2808, 2821, 2837, 2884, 2924, 2961, 2972, 3005, 3012, 3029, 3066, 3083, 3093, 3104, 3120, 3139, 3146, 3164, 3199, 3209, 3228, 3241, 3262, 3289, 3328, 3347, 3357, 3379, 3408, 3415, 3454, 3479, 3511, 3580, 3597, 3613, 3635, 3649, 3666, 3693, 3730, 3750, 3763, 3777, 3786, 3821, 3845, 3852, 3876, 3887, 3911, 3941, 3954, 3984, 4007, 4029, 4050, 4056, 4084, 4124, 4137, 4173, 4196, 4213, 4230, 4243, 4252, 4257, 4265, 4275, 4284, 4299, 4305, 4331, 4339, 4351, 4375, 4408, 4440, 4455, 4475, 4494, 4518, 4528, 4545, 4581, 4596, 4629, 4650, 4675, 4691, 4713, 4742, 4770, 4792, 4815, 4828, 4842, 4852, 4863, 4879, 4886, 4893, 4904, 4918, 4934, 4956, 4994, 5014, 5043, 5068, 5099, 5118, 5146, 5180, 5199, 5227, 5249, 5281, 5311, 5341, 5358, 5380, 5394, 5424, 5436, 5461, 5476, 5506, 5515, 5538, 5565, 5605, 5620, 5651, 5655, 5669, 5720, 5741, 5746, 5786, 5797, 5810, 5838, 5845, 5855, 5875, 5892, 5921, 5955, 5973, 5997, 6020, 6040, 6066, 6080, 6094, 6120, 6139, 6158, 6166, 6196, 6211, 6225, 6250, 6268, 6309, 6316, 6327, 6338, 6358, 6376, 6391, 6413, 6440, 6458, 6465, 6482, 6502, 6516, 6526, 6539, 6550, 6563, 6578, 6587, 6602, 6612, 6625, 6633, 6673, 6713, 6744, 6762, 6779, 6814, 6826, 6864, 6884, 6945, 6971, 6999, 7023, 7042, 7074, 7089, 7097, 7131, 7159, 7184, 7206, 7220, 7228, 7246, 7271, 7286, 7332, 7352, 7371, 7409, 7471, 7489, 7495, 7522, 7563, 7572, 7584, 7624, 7651, 7668, 7690, 7701, 7707, 7723, 7750, 7766, 7781, 7790, 7809, 7828, 7860, 7890, 7923, 7958, 7974, 7992, 8026, 8039, 8049, 8079, 8110, 8143, 8158, 8176, 8216, 8234, 8265, 8278, 8294, 8309, 8330, 8348, 8374, 8393, 8409, 8435, 8455, 8468, 8487, 8497, 8521, 8543, 8574, 8583, 8598, 8628, 8649, 8669, 8676, 8701, 8728, 8743, 8755, 8761, 8782, 8796, 8804, 8813, 8823, 8839, 8848, 8864, 8904, 8929, 8954, 8966, 9002, 9013, 9036, 9085, 9114, 9131, 9143, 9162, 9215, 9223, 9245, 9260, 9274, 9288, 9303, 9325, 9358, 9380, 9404, 9419, 9436, 9447, 9470, 9479, 9515, 9535, 9551, 9571, 9576, 9601, 9619, 9666, 9690, 9715, 9744, 9755, 9771, 9797, 9818, 9833, 9873, 9896, 9915, 9931, 9935, 9943, 9956, 9969, 9980, 9995, 10036, 10080, 10106, 10137, 10156, 10163, 10177, 10190, 10201, 10211, 10222, 10229, 10243, 10255, 10271, 10318, 10355, 10374, 10403, 10432, 10457, 10482, 10516, 10554, 10585, 10600, 10636, 10674, 10683, 10692, 10719, 10735, 10750, 10762, 10788, 10815, 10827, 10844, 10858, 10877, 10897, 10904, 10948, 10965, 10984, 11007, 11021, 11046, 11077, 11111, 11119, 11157, 11164, 11189, 11213, 11232, 11242, 11265, 11272, 11286, 11305, 11318, 11335, 11354, 11366, 11377, 11394, 11415, 11443, 11470, 11499, 11539, 11558, 11563, 11582, 11588, 11603, 11622, 11643, 11649, 11659, 11665, 11674, 11686, 11694, 11724, 11783, 11834, 11883, 11940, 11964, 11999, 12018]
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
pd.DataFrame(rows_).to_csv(RUN+"edgestep220_c3_INTERNAL.csv",index=False)
import pickle;pickle.dump({j:STASH[j] for j in STASH},open(RUN+"stash220_c3_INTERNAL.pkl","wb"));print("DONE",len(rows_))
