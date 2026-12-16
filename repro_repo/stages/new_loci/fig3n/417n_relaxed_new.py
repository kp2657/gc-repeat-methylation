"""407: full autosomal scan with the 406 best-of-3 de novo window + 4-quantile caller. Adaptive permutation (within-ancestry length permutation, whole procedure redone): 20 -> 100 -> 1000 -> 5000. Env SHARD, NSHARD. Resumable; writes outputs/cpg_all/fs407_s<SHARD>_INTERNAL.csv"""
import sys,os,glob,warnings,time;warnings.filterwarnings("ignore")
SHARD=int(os.environ.get("SHARD","0"));NSHARD=int(os.environ.get("NSHARD","1"))
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(HERE);sys.argv=["x","0","16"]
s=open('/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pilot/scripts/fig3n/406rn.py').read();exec(s[:s.index("rng=np.random.default_rng(15)")])
d0=pd.read_csv('/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pilot/new_methyl/new1651.trgt.bed',sep=chr(9),header=None,usecols=[0]);d0.columns=["chrom"];d0["idx"]=np.arange(len(d0))
d0=d0[~d0.chrom.isin(["chrX","chrY","chrM"])].sort_values("idx");SK=set(int(x) for x in open("/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pilot/new_methyl/fig3/skip_outlier_idx_new.txt").read().split());d0=d0[d0.idx.astype(int).isin(SK)];d0=d0[d0.idx.astype(int)%NSHARD==SHARD]
OUTF='/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pilot/new_methyl/fig3/fs417n%s_s%d_INTERNAL.csv'%(os.environ.get('TAG',''),SHARD)
import csv
done=set(int(r[0]) for i,r in enumerate(csv.reader(open(OUTF))) if i>0 and r and r[0]!="idx") if os.path.exists(OUTF) else set()
rng=np.random.default_rng(1000+SHARD);t0=time.time();first=not os.path.exists(OUTF)
print("shard",SHARD,"loci",len(d0),"done",len(done),flush=True)
for _,r in d0.iterrows():
    j=int(r.idx)
    if j in done:continue
    t1=time.time()
    try:
        up,hl,A,G,Ll,f=prep3(j);hl=np.asarray(hl,float);o=run(f,up,hl)
        if o is None:row=dict(idx=j,chrom=r.chrom,status="skip");
        else:
            grp=[np.where(np.asarray(A)==a)[0] for a in np.unique(np.asarray(A))];null=[]
            def ext(n):
                for _i in range(n):
                    hp=hl.copy()
                    for g in grp:hp[g]=rng.permutation(hl[g])
                    oo=run(f,up,hp);null.append(oo["stat"] if oo else 0.0)
            ext(20)
            for tot,cmax in ((20,5),(100,5),(1000,10),(5000,10**9)):
                if len(null)<tot:ext(tot-len(null))
                c=int(np.sum(np.array(null)>=o["stat"]))
                if c>=cmax:break
            p=(1+c)/(1+len(null))
            row=dict(idx=j,chrom=r.chrom,status="ok",nperm=len(null),p=p,stat=round(o["stat"],3),null_max=round(float(max(null)),3),rule=o.get("rule"),ncpg=(o["w"][1]-o["w"][0]+1) if o["w"] else 0,wlo=float(up[o["w"][0]]) if o["w"] else None,whi=float(up[o["w"][1]]) if o["w"] else None,q=o.get("q"),k=o.get("k"),exp=round(o.get("exp",0),3),nR=o.get("nR"),nhap=len(hl))
        row["sec"]=round(time.time()-t1,1)
    except Exception as e:row=dict(idx=j,chrom=r.chrom,status="ERR:"+repr(e)[:100])
    pd.DataFrame([row]).to_csv(OUTF,mode="a",header=first,index=False);first=False
print("shard done",SHARD,int(time.time()-t0),flush=True)
