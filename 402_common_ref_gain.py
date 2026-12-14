"""402: common-allele-referenced gain caller. Common lengths = >=20 haplotypes. Threshold = 99.9th pct of window methylation among common-length haplotypes. Flag rare-length haplotypes above it and longer than common median. Exact binomial vs 0.001 exceedance. Null: shuffle methylation."""
import sys,os,glob
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(HERE);sys.argv=["x","0","16"]
src=open("378_effect_hapgroup.py").read();src=src[:src.index("from scipy.stats import rankdata as _rd")];exec(src)
from scipy.stats import binomtest
CA="outputs/cpg_all/"
J=pd.read_csv(CA+"jadhav_route_M_check_INTERNAL.csv");J=J[J.idx.notna()].copy();J["idx"]=J.idx.astype(int)
H=pd.concat([pd.read_csv(f) for f in glob.glob(CA+"hap5_s*_INTERNAL.csv")]).drop_duplicates("idx").set_index("idx")
conf=["AFF3","PCMTD2","C11orf80","DIP2B","FAM193B","FRA10AC1","LINGO3","DPYSL4"]
rng=np.random.default_rng(12);Q=0.999;CM=20
def call(hm,hl):
    u,c=np.unique(hl,return_counts=True);com=np.isin(hl,u[c>=CM])
    if com.sum()<200:return None
    thr=np.quantile(hm[com],Q);cm=np.median(hl[com]);rare=(~com)&(hl>cm)
    n=int(rare.sum())
    if n<3:return dict(n_rare=n,n_flag=0,exp=0.0,p=1.0,thr=thr)
    k=int((hm[rare]>thr).sum());p=binomtest(k,n,1-Q,alternative="greater").pvalue
    return dict(n_rare=n,n_flag=k,exp=n*(1-Q),p=p,thr=thr)
rows=[]
for _,r in J[J.gene.isin(conf)].iterrows():
    j=int(r.idx)
    if j not in H.index or pd.isna(H.loc[j].get("gain_rs")):print(j,r.gene,"no window",flush=True);continue
    h=H.loc[j];up,hl,A,G,Ll,f=prep3(j);reg=(up>=h.gain_rs)&(up<=h.gain_re);hm=np.nanmean(f[:,reg],axis=1);ok=np.isfinite(hm)&np.isfinite(hl);hm=hm[ok];hl=hl[ok]
    o=call(hm,hl)
    if o is None:print(j,r.gene,"too few common",flush=True);continue
    nul=[call(rng.permutation(hm),hl)["p"]<0.05 for _ in range(200)]
    o.update(idx=j,gene=r.gene,nhap=len(hm),null_rate=round(float(np.mean(nul)),3));rows.append(o);print({k:(round(v,4) if isinstance(v,float) else v) for k,v in o.items()},flush=True)
pd.DataFrame(rows).to_csv(CA+"proto402_INTERNAL.csv",index=False);print("done")
