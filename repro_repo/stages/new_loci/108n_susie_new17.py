
# 108n: SuSiE (108b4 one()) on the 17 new Fig 2 loci. Outputs only under pilot/new_methyl/permscan/susie_new17/
import os,sys,json,numpy as np,pandas as pd
W=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/"); P=W+"pilot/new_methyl/permscan/"; OUT=P+"susie_new17/"; os.makedirs(OUT,exist_ok=True)
KS=[int(x) for x in os.environ.get("KS","").split(",") if x]
src=open(W+"pipeline/108b4_susie_f2.py").read(); src=src[:src.index("def worker(")]
sys.argv=["x","1"]; __file__=W+"pipeline/108b4_susie_f2.py"
exec(src)
WD=os.path.expanduser("~/tags_snp105_new17/"); os.makedirs(WD,exist_ok=True)
exec(open(W+"pilot/scripts/new_shim.py").read())   # defines mlen, bed
T=pd.read_csv(P+"fig2_new17_targets_INTERNAL.csv")
bd=pd.read_csv(W+"pilot/new_methyl/new1651.trgt.bed",sep=chr(9),header=None)
t=pd.DataFrame({"idx":T.idx.astype(int),"grp":"new","chrom":[bd.iloc[int(j),0] for j in T.idx],"lo":T.lo.astype(int),"hi":T.hi.astype(int)}).reset_index(drop=True)
pers=np.array([int(x) for x in open(os.path.expanduser("~/hap_rows_new/persons_new.txt")).read().split()])
cv=pd.read_csv(W+"pipeline/outputs/fig1/person_covariates.csv").set_index("person").loc[pers]
pc=pd.read_csv(os.path.expanduser("~/ancestry_preds.tsv"),sep=chr(9),usecols=["research_id","pca_features"]).set_index("research_id")
PC=np.full((len(pers),16),np.nan)
for i,p in enumerate(pers):
    if p in pc.index: PC[i]=json.loads(pc.pca_features[p])[:16]
COV=np.column_stack([cv.age.astype(float).values,cv.male.astype(float).values,PC])
kf=WD+"keep.txt"; open(kf,"w").write("#IID"+chr(10)+chr(10).join(str(p) for p in pers)+chr(10))
man=[l.split(chr(9))[0] for l in open(W+"pilot/results/full_v2/persons_scanned_manifest.tsv").read().split(chr(10))[1:] if l.strip()]
si={p:i for i,p in enumerate(man)}; selp=np.array([si.get(str(p),-1) for p in pers])
LA=np.load(W+"pilot/new_methyl/arrays/long_len_units_loci_major.npy",mmap_mode="r"); SA=np.load(W+"pilot/new_methyl/arrays/short_len_units_loci_major.npy",mmap_mode="r")
class Arr:
    def __init__(s,A): s.A=A
    def __getitem__(s,j):
        v=np.full(len(pers),np.nan); ok=selp>=0; v[ok]=np.asarray(s.A[j],float)[selp[ok]]*float(mlen[j]); return v
RM=pd.read_csv(P+"region_means_new17_INTERNAL.csv"); pidx={int(p):i for i,p in enumerate(pers)}
def load_y(k):
    j=int(t.idx[k]); d=RM[RM.idx==j]; a=np.zeros(len(d),dtype=[("p","i4"),("y","f4")]); a["p"]=[pidx[int(x)] for x in d.person_id]; a["y"]=d.y.values; return a
kf_=kf
rows=[]
for k in (KS or range(len(t))):
    try: r=one(k,t,pers,COV,kf,Arr(LA),Arr(SA))
    except Exception as e: r=dict(k=k,idx=int(t.idx[k]),note="err:"+str(e)[:80])
    rows.append(r); print(r,flush=True)
    pd.DataFrame(rows).to_csv(OUT+"susie_new17%s_INTERNAL.csv"%os.environ.get("TAG",""),index=False)
