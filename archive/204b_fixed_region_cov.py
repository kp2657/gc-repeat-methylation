# 204 fixed-region allele-level test at the paired cross-fit regions (missed vs recovered by region-first). Region = paired AB / BA CpG interval; test = person-clustered region mean vs length rank (170h mixed_cl) on ALL alleles; control = up to 25 same-width windows in the same flank. Caveat: region chosen on paired halves (different split), so p is not clean; compare missed vs recovered and vs control windows.
import os,glob,warnings
import numpy as np,pandas as pd
warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
RUN=HERE+"outputs/run_2026-12-01/"
SH=int(os.environ.get("MYSHARD","0"));NS=int(os.environ.get("MYNSH","1"))
T0=pd.read_csv(RUN+"missed_vs_recovered_paired_INTERNAL.csv")
T0=T0[~T0.rec] if os.environ.get("ONLYMISSED") else T0
ids=sorted(T0.idx.astype(int).tolist())[SH::NS]
os.environ["LOCI"]=",".join(map(str,ids));os.environ["STAT"]="wp";os.environ["QTH"]="0.2";os.environ["MINC"]="3";os.environ["NULLSEED"]="0";os.environ["NSH"]="1";os.environ["SHARD"]="0"
CFs=[pd.read_csv(f) for f in glob.glob(HERE+"outputs/**/crossfit_*hits_INTERNAL.csv",recursive=True)]
CF=pd.concat(CFs).drop_duplicates("idx").set_index("idx")
src=open(HERE+"170h_region_mixed_cfg.py").read()
pre=src[:src.index("rows=[];store={}")]
exec(pre)
def X_run(j):
    ix,X,Y=b.build_XY(j)
    if len(ix)<100: return None
    uh,up,f,hg,isal=matrix(j)
    pos={int(p):i for i,p in enumerate(ix)};Pn=(uh//2).astype(int);Hn=(uh%2).astype(int)
    kp=np.array([int(p) in pos for p in Pn])&(hg>=0)
    if kp.sum()<100: return None
    rl=int(bed[j][2])-int(bed[j][1]);cs_=(up>=-1000)&(up<=rl+1000)&((up<0)|(up>rl))
    if cs_.sum()<3: return None
    f=f[kp][:,cs_];upf=up[cs_];Pk=Pn[kp];Hk=Hn[kp];gk=hg[kp]
    L=np.array([X[pos[int(p)],h] for p,h in zip(Pk,Hk)],float);Lr=rankdata(L)/len(L)
    gp=int(bed[j][1])+upf.astype(np.int64)
    def reg(m_):
        sub=f[:,m_];cnt=np.isfinite(sub).sum(1)
        return np.where(cnt>=np.ceil(float(os.environ.get("COVMIN","0.5"))*sub.shape[1]),np.nanmean(np.where(np.isfinite(sub),sub,np.nan),1),np.nan),float(np.isfinite(sub).mean())
    row=dict(idx=j,nhap=int(kp.sum()),nflank=int(cs_.sum()))
    for nm in ("AB","BA"):
        a0=CF.loc[j,nm+"_start"] if j in CF.index else np.nan;a1=CF.loc[j,nm+"_end"] if j in CF.index else np.nan
        if not np.isfinite(a0): row[nm+"_nm"]=0;continue
        m_=(gp>=a0)&(gp<=a1);k=int(m_.sum());row[nm+"_nm"]=k;row[nm+"_nexp"]=CF.loc[j,nm+"_ncpg"]
        if k<1: continue
        r_,cov=reg(m_);be,t,p=mixed_cl(r_,Lr,gk,Pk);row[nm+"_beta"]=be;row[nm+"_t"]=t;row[nm+"_p"]=p;row[nm+"_cov"]=cov;row[nm+"_pbeta"]=CF.loc[j,nm+"_beta"]
        if os.environ.get("NOCTRL"): row[nm+"_ctrl_frac"]=np.nan;continue
        n=len(gp);ts=[]
        st=np.unique(np.linspace(0,max(n-k,0),25).astype(int))
        for s in st:
            mm=np.zeros(n,bool);mm[s:s+k]=True
            if (np.abs(gp[mm]-gp[m_].mean())<1).all(): continue
            rr,_=reg(mm);_,tt,_=mixed_cl(rr,Lr,gk,Pk)
            if np.isfinite(tt): ts.append(abs(tt))
        row[nm+"_ctrl_n"]=len(ts);row[nm+"_ctrl_frac"]=float(np.mean(np.array(ts)>=abs(t))) if ts and np.isfinite(t) else np.nan
    return row
rows=[]
for j in ids:
    try: r=X_run(j)
    except Exception as e: r=dict(idx=j,err=str(e)[:90])
    if r is None: r=dict(idx=j,err="skip")
    rows.append(r);pd.DataFrame(rows).to_csv(RUN+"fixedreg204%s_s%d_INTERNAL.csv"%(os.environ.get("TAG",""),SH),index=False)
    print(len(rows),len(ids),flush=True)
print("DONE",flush=True)
