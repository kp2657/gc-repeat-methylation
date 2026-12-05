# 210: per-locus length-driven metrics at outlier-ID loci
# 208 (v2: called haplotypes from run141_137k calls, red = gain, blue = loss) example panels for four label groups (region-based per-allele methylation vs length). Red = length-outlier alleles (>= 10x p90 length), grey = other alleles, black = length-level means (>= 3 alleles).
import os,glob,warnings
import numpy as np,pandas as pd
warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
RUN=HERE+"outputs/run_2026-12-01/"
M=pd.read_csv(RUN+"primary_labels_min4_INTERNAL.csv")
TG=pd.read_csv(HERE+"outputs/cpg_all/region_means/targets.csv").drop_duplicates("idx").set_index("idx")
CF=pd.concat([pd.read_csv(f) for f in glob.glob(HERE+"outputs/**/crossfit_*hits_INTERNAL.csv",recursive=True)]).drop_duplicates("idx").set_index("idx")
rng=np.random.RandomState(5)
CALLS=pd.read_csv(HERE+"outputs/cpg_all/run141_137k_all_calls_INTERNAL.csv",usecols=["idx","person","hap","dir"])

import numpy as np
CALLS=pd.read_csv(HERE+"outputs/cpg_all/run141_137k_all_calls_INTERNAL.csv",usecols=["idx","person","hap","dir"])
M=None
hit=pd.read_csv(RUN+"outlier_ids_bh05_idx.csv").idx.astype(int).tolist()
os.environ["LOCI"]=",".join(map(str,hit));os.environ["STAT"]="wp";os.environ["QTH"]="0.2";os.environ["MINC"]="3";os.environ["NULLSEED"]="0";os.environ["NSH"]="1";os.environ["SHARD"]="0"
TG=pd.DataFrame(columns=["lo","hi"]);CF=pd.DataFrame()
src=open(HERE+"170h_region_mixed_cfg.py").read()
pre=src[:src.index("rows=[];store={}")]
exec(pre)
def data(j):
    ix,X,Y=b.build_XY(j);uh,up,f,hg,isal=matrix(j)
    pos={int(p):i for i,p in enumerate(ix)};Pn=(uh//2).astype(int);Hn=(uh%2).astype(int)
    kp=np.array([int(p) in pos for p in Pn])&(hg>=0)
    rl=int(bed[j][2])-int(bed[j][1]);cs_=(up>=-1000)&(up<=rl+1000)&((up<0)|(up>rl))
    f=f[kp][:,cs_];upf=up[cs_];Pk=Pn[kp];Hk=Hn[kp]
    L=np.array([X[pos[int(p)],h] for p,h in zip(Pk,Hk)],float);gp=int(bed[j][1])+upf.astype(np.int64)
    mk=np.ones(len(gp),bool)
    mf=np.zeros(len(L))
    Pk_=Pk;Hk_=Hk;mlen=len(bed[j][3].split("MOTIFS=")[1].split(";")[0].split(",")[0]);ratio=np.nanmedian(L)/max(rl,1)
    ln=L/mlen if ratio>0.3 else L.copy();k=np.isfinite(ln)&np.isfinite(mf);return ln[k],mf[k],bed[j][0],int(mk.sum()),Pk_[k],Hk_[k]

rows=[]
dd=CALLS.copy()
for j in hit:
    try:
        ln,mf,ch,nc,pk,hk=data(j)
    except Exception as ex:
        rows.append(dict(idx=j,err=str(ex)[:80]));continue
    cj=dd[dd.idx==j];cs=set(zip(cj.person.astype(int),cj.hap.astype(int)))
    called=np.array([(int(p),int(h)) in cs for p,h in zip(pk,hk)])
    n=len(ln);nc_=int(called.sum())
    if n<50 or nc_<3: rows.append(dict(idx=j,n=n,ncalled=nc_));continue
    p90=np.percentile(ln,90);thr=10*p90;tail=ln>=thr
    L10=np.percentile(ln[called],10);hi=ln>=L10
    g=cj.dir.value_counts()
    rows.append(dict(idx=j,n=n,ncalled=nc_,p90=p90,n_tail=int(tail.sum()),frac_tail_alleles=tail.mean(),frac_calls_in_tail=float((called&tail).sum()/nc_),L10_called=L10,f_high=float(hi.mean()),rate_high=float(called[hi].mean()),rate_low=float(called[~hi].mean()) if (~hi).any() else np.nan,med_all=float(np.median(ln)),med_called=float(np.median(ln[called])),n_lev=int(len(np.unique(np.round(ln)))),ngain=int(g.get("gain",0)),nloss=int(g.get("loss",0))))
pd.DataFrame(rows).to_csv(RUN+"outlier_length_metrics_INTERNAL.csv",index=False);print("done",len(rows))
