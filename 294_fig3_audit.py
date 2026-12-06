# 294 Fig 3 gap-rule audit (counts). Usage: OUTD=g292 python 294_fig3_audit.py -> outputs/cpg_all/<OUTD>/audit_<OUTD>_INTERNAL.csv + printed summary
import os,sys,glob,numpy as np,pandas as pd
H=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,H);os.chdir(H)
from config import IN
OUTD=os.environ.get("OUTD","g292");C=H+"outputs/cpg_all/";G=C+OUTD+"/"
R=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(G+"g292_regions_s*_INTERNAL.csv"))])
D=H+"outputs/run_2026-12-01/"
t=pd.read_csv(D+"taxonomy_final218_INTERNAL.csv").merge(pd.read_csv(D+"ndistinct_all_INTERNAL.csv")[["idx","nd"]],on="idx")
U=set(t[t.nd>=4].idx)   # Fig 1 analysed variable repeats (11,258)
L=np.load(IN+"trgt_parsed/long_len_loci_major.npy",mmap_mode="r");nlen=pd.Series(np.isfinite(np.asarray(L,float)).sum(0))
R=R[R.idx.isin(U)]
loc=R.groupby("idx").agg(nreg=("region",lambda s:int((~s.isin(["none","error"])).sum())),npass=("passed","sum"),err=("region",lambda s:(s=="error").any()))
loc["n_len_persons"]=nlen.reindex(loc.index).values
ch=R[R.chosen==True].set_index("idx")
loc=loc.join(ch[["region","dir","cut","n_out","n_out_pers","n_assessed","ncpg"]],how="left")
loc["status"]=np.where(loc.err,"error",np.where(loc.nreg==0,"no_candidate_region",np.where(loc.npass>0,"two_state","no_gap")))
loc.loc[(loc.status=="two_state")&(loc.n_len_persons<50),"status"]="two_state_but_<50_length_persons"
loc.to_csv(G+"audit_"+OUTD+"_INTERNAL.csv")
print("universe (Fig 1 analysed)",len(U),"| loci with calls in universe",len(loc))
print(loc.status.value_counts().to_string())
ts=loc[loc.status=="two_state"]
print("two-state by direction:",ts.dir.value_counts().to_dict())
print("outliers per two-state locus: median",ts.n_out.median(),"IQR",ts.n_out.quantile([.25,.75]).tolist(),"max",ts.n_out.max())
print("outlier persons per locus: median",ts.n_out_pers.median())
print("loci with >1 passing region:",int((ts.npass>1).sum()))
for j in (1802,4370,5395,3083):
    if j in loc.index: r=loc.loc[j];print(j,r.status,r.dir,r.cut,r.n_out,r.n_out_pers,r.npass)
    else: print(j,"not in audited set")
