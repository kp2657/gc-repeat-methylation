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
groups=[("Unlabelled, poor fit","unlabelled_unclassified"),("Mixed: graded + outlier","mixed_graded+outlier"),("Mixed: step-off + outlier","mixed_step_off+outlier"),("Outlier only","outlier_only")]
pick={}
for t,l in groups:
    c=M[M.label4==l]
    if l=="unlabelled_unclassified": c=c[c.n_len4>=8]
    ids=c.idx.astype(int).tolist();rng.shuffle(ids);pick[t]=ids[:3]
allids=[i for v in pick.values() for i in v]
os.environ["LOCI"]=",".join(map(str,sorted(allids)));os.environ["STAT"]="wp";os.environ["QTH"]="0.2";os.environ["MINC"]="3";os.environ["NULLSEED"]="0";os.environ["NSH"]="1";os.environ["SHARD"]="0"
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
    if j in TG.index: lo,hi=TG.loc[j,"lo"],TG.loc[j,"hi"]
    else: lo=np.nanmin([CF.loc[j,"AB_start"],CF.loc[j,"BA_start"]]);hi=np.nanmax([CF.loc[j,"AB_end"],CF.loc[j,"BA_end"]])
    mk=(gp>=lo)&(gp<=hi);sub=f[:,mk];cnt=np.isfinite(sub).sum(1);ok=cnt>=np.ceil(0.25*sub.shape[1])
    mf=np.where(ok,np.nanmean(np.where(np.isfinite(sub),sub,np.nan),1),np.nan)
    Pk_=Pk;Hk_=Hk;mlen=len(bed[j][3].split("MOTIFS=")[1].split(";")[0].split(",")[0]);ratio=np.nanmedian(L)/max(rl,1)
    ln=L/mlen if ratio>0.3 else L.copy();k=np.isfinite(ln)&np.isfinite(mf);return ln[k],mf[k],bed[j][0],int(mk.sum()),Pk_[k],Hk_[k]
import matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
fig,axs=plt.subplots(4,3,figsize=(7.4,8.2))
for r,(t,l) in enumerate(groups):
    for c in range(3):
        ax=axs[r,c]
        if c>=len(pick[t]): ax.axis("off");continue
        j=pick[t][c];ln,mf,ch,nc,pk,hk=data(j);cj=CALLS[CALLS.idx==j];dm={(int(a),int(b)):d_ for a,b,d_ in zip(cj.person,cj.hap,cj.dir)}
        kg=np.array([dm.get((int(a),int(b)),"")  for a,b in zip(pk,hk)]);kg2=np.array([dm.get((int(a),1-int(b)),"")  for a,b in zip(pk,hk)])
        if (kg!="").sum()<(kg2!="").sum(): kg=kg2
        tail=kg!=""
        n=len(ln);sel=rng.choice(n,min(n,3000),replace=False)
        ax.scatter(ln[sel][~tail[sel]],mf[sel][~tail[sel]],s=2,c="0.65",alpha=0.25,lw=0)
        ax.scatter(ln[kg=="gain"],mf[kg=="gain"],s=6,c="#D55E00",alpha=0.8,lw=0)
        ax.scatter(ln[kg=="loss"],mf[kg=="loss"],s=6,c="#0072B2",alpha=0.8,lw=0)
        lv=np.round(ln).astype(int);df=pd.DataFrame({"l":lv,"m":mf}).groupby("l").agg(m=("m","mean"),n=("m","size"));df=df[df.n>=3]
        ax.plot(df.index,df.m,"o-",c="k",ms=2.5,lw=0.7)
        rw=M[M.idx==j].iloc[0]
        ax.set_xscale("log");ax.set_ylim(-0.03,1.03);from matplotlib.ticker import ScalarFormatter,NullFormatter;ax.xaxis.set_major_formatter(ScalarFormatter());ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_title("locus %d %s levels %s  called haps: %d gain, %d loss"%(j,ch,int(rw.n_len4) if pd.notna(rw.n_len4) else 0,int((kg=="gain").sum()),int((kg=="loss").sum())),fontsize=6.5)
        ax.tick_params(labelsize=6)
        if c==0: ax.set_ylabel(t+"\nregion methylation",fontsize=6.5)
        if r==3: ax.set_xlabel("allele length (repeat units)",fontsize=6.5)
fig.tight_layout();os.makedirs(HERE+"outputs/figs/supp",exist_ok=True)
out=HERE+"outputs/figs/supp/examples_unlabelled_mixed_outlier_v2.png";fig.savefig(out,dpi=220);print("saved",out,pick)
