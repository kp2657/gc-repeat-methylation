# 205 selection-clean fixed-region test: region chosen from the PAIRED long-minus-short data of persons in one half (170h HALF, seed 7), tested on ALLELE-level region means of the persons in the OTHER half (person-clustered mixed_cl vs length rank). Both directions. Targets: 344 primary-set loci (missed vs recovered by region-first).
import os,glob,warnings,importlib.util,sys
import numpy as np,pandas as pd
from scipy import stats
warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
RUN=HERE+"outputs/run_2026-12-01/"
SH=int(os.environ.get("MYSHARD","0"));NS=int(os.environ.get("MYNSH","1"));COVMIN=float(os.environ.get("COVMIN","0.25"));TAG=os.environ.get("TAG","")
T0=pd.read_csv(RUN+"missed_vs_recovered_paired_INTERNAL.csv")
CF=pd.concat([pd.read_csv(f) for f in glob.glob(HERE+"outputs/**/crossfit_*hits_INTERNAL.csv",recursive=True)]).drop_duplicates("idx").set_index("idx")
T0["chrom"]=T0.idx.map(CF.chrom)
chs=sorted(T0.chrom.dropna().unique(),key=lambda x:(len(x),x))
mych=set(chs[SH::NS])
mine=T0[T0.chrom.isin(mych)]
tg=set(mine.idx.astype(int));GR=dict(zip(T0.idx.astype(int),T0.grp));RC=dict(zip(T0.idx.astype(int),T0.rec))
os.environ["LOCI"]=",".join(map(str,sorted(tg)));os.environ["STAT"]="wp";os.environ["QTH"]="0.2";os.environ["MINC"]="3";os.environ["NULLSEED"]="0";os.environ["NSH"]="1";os.environ["SHARD"]="0"
src=open(HERE+"170h_region_mixed_cfg.py").read()
pre=src[:src.index("rows=[];store={}")]
exec(pre)
sys.argv=["x","10","1"]
spec=importlib.util.spec_from_file_location("m103",HERE+"103_cpg_person_level_window_free.py");M103=importlib.util.module_from_spec(spec);spec.loader.exec_module(M103);MINN=M103.MINN
def bhq(p):
    p=np.asarray(p,float);n=len(p);o=np.argsort(p);q=np.empty(n);r=p[o]*n/(np.arange(n)+1);q[o]=np.minimum.accumulate(r[::-1])[::-1];return np.minimum(q,1)
def call_reg(X):
    n=np.isfinite(X).sum(0);ok=n>=MINN
    with np.errstate(all="ignore"):
        mu=np.nanmean(X,0);sd=np.nanstd(X,0,ddof=1);t=mu/(sd/np.sqrt(n));p=2*stats.t.sf(np.abs(t),n-1)
    idx=np.where(ok&np.isfinite(p))[0]
    if len(idx)<3: return None
    q=bhq(p[idx]);sig=q<0.05;best=None;i=0
    while i<len(idx):
        if not sig[i]: i+=1;continue
        sg=np.sign(t[idx[i]]);j=i
        while j+1<len(idx) and sig[j+1] and np.sign(t[idx[j+1]])==sg: j+=1
        if j-i+1>=3:
            sc=np.abs(t[idx[i:j+1]]).sum()
            if best is None or sc>best[0]: best=(sc,idx[i:j+1],sg)
        i=j+1
    return best
def allele_prep(j):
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
    return f,int(bed[j][1])+upf.astype(np.int64),Lr,gk,Pk,HALF[Pk].astype(bool)
rows=[]
def save(): pd.DataFrame(rows).to_csv(RUN+"cleanreg205%s_s%d_INTERNAL.csv"%(TAG,SH),index=False)
done=set()
for HITS in (False,True):
    PV=HERE+"outputs/cpg_all/"+("paired_rows_hits/" if HITS else "paired_rows/")
    z=np.load(PV+"phase.npz");loci=z["loci"]
    for ch in sorted(mych):
        try: c=int(ch.replace("chr",""))
        except: c=None
        fs=sorted(glob.glob(PV+"w*_b*_c%d.npy"%c)) if c else []
        if not fs: continue
        A=np.concatenate([np.load(f) for f in fs]);A=A[np.argsort(A["k"],kind="stable")];ks,st=np.unique(A["k"],return_index=True);en=np.append(st[1:],len(A))
        for k,a,b_ in zip(ks,st,en):
            j=int(loci[k])
            if j not in tg or j in done: continue
            row=dict(idx=j,grp=GR[j],rec=RC[j])
            try:
                s_,e_=int(bed[j][1]),int(bed[j][2]);R=A[a:b_];R=R[(R["pos"]<s_)|(R["pos"]>e_)]
                pp_=np.unique(R["p"])
                if len(pp_)<2*MINN: row["err"]="fewpaired";rows.append(row);done.add(j);save();continue
                ap=np.unique(R["pos"]);M=np.full((len(pp_),len(ap)),np.nan);M[np.searchsorted(pp_,R["p"]),np.searchsorted(ap,R["pos"])]=R["d"]
                hs=HALF[pp_.astype(int)].astype(bool);row["npair"]=len(pp_)
                P=allele_prep(j)
                if P is None: row["err"]="noallele";rows.append(row);done.add(j);save();continue
                f,gp,Lr,gk,Pk,hf=P
                for nm,sel in (("AtoB",True),("BtoA",False)):
                    best=call_reg(M[hs==sel])
                    if best is None: row[nm+"_nsel"]=0;continue
                    cols=best[1];lo,hi=ap[cols].min(),ap[cols].max();row[nm+"_nsel"]=len(cols)
                    mk=(gp>=lo)&(gp<=hi);tst=hf==(not sel);row[nm+"_nm"]=int(mk.sum())
                    if mk.sum()<1: continue
                    sub=f[tst][:,mk];cnt=np.isfinite(sub).sum(1)
                    r_=np.where(cnt>=np.ceil(COVMIN*sub.shape[1]),np.nanmean(np.where(np.isfinite(sub),sub,np.nan),1),np.nan)
                    be,t,p=mixed_cl(r_,Lr[tst],gk[tst],Pk[tst]);row[nm+"_beta"]=be;row[nm+"_t"]=t;row[nm+"_p"]=p;row[nm+"_cov"]=float(np.isfinite(sub).mean())
            except Exception as e: row["err"]=str(e)[:90]
            rows.append(row);done.add(j);save();print(len(rows),len(tg),flush=True)
save();print("DONE",len(rows),len(tg),flush=True)
