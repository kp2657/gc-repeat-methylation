"""403: multi-quantile common-reference gain caller. Common = lengths with >=20 haplotypes. Reference quantiles 0.90,0.95,0.99,0.999 of common-allele window methylation; expected rate = empirical exceedance of common alleles at that threshold; rare = non-common and longer than common median... longer than max common length. Exact binomial, min p x4 (Bonferroni). Null: shuffle methylation, whole procedure."""
import sys,os,glob,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(HERE);sys.argv=["x","0","16"]
src=open("378_effect_hapgroup.py").read();src=src[:src.index("from scipy.stats import rankdata as _rd")];exec(src)
from scipy.stats import binomtest
CA="outputs/cpg_all/"
J=pd.read_csv(CA+"jadhav_route_M_check_INTERNAL.csv");J=J[J.idx.notna()].copy();J["idx"]=J.idx.astype(int)
H=pd.concat([pd.read_csv(f) for f in glob.glob(CA+"hap5_s*_INTERNAL.csv")]).drop_duplicates("idx").set_index("idx")
conf=["AFF3","PCMTD2","C11orf80","DIP2B","FAM193B","FRA10AC1","LINGO3","DPYSL4"]
rng=np.random.default_rng(13);QS=(0.90,0.95,0.99,0.999);CM=20
def call(hm,hl,full=True):
    u,c=np.unique(hl,return_counts=True);cl=u[c>=CM];com=np.isin(hl,cl)
    if com.sum()<200:return None
    rare=(~com)&(hl>cl.max());n=int(rare.sum())
    if n<3:return dict(n_rare=n,p=1.0,q=None,k=0,exp=0.0)
    best=None
    for q in QS:
        thr=np.quantile(hm[com],q);p0=max(float((hm[com]>thr).mean()),1/len(hm[com]));k=int((hm[rare]>thr).sum())
        p=binomtest(k,n,p0,alternative="greater").pvalue
        if best is None or p<best["p"]:best=dict(n_rare=n,p=p,q=q,k=k,exp=n*p0)
    best["p"]=min(1.0,best["p"]*len(QS));return best
rows=[]
for _,r in J[J.gene.isin(conf)].iterrows():
    j=int(r.idx)
    if j not in H.index or pd.isna(H.loc[j].get("gain_rs")):continue
    h=H.loc[j];up,hl,A,G,Ll,f=prep3(j);reg=(up>=h.gain_rs)&(up<=h.gain_re)
    if reg.sum()==0:continue
    hm=np.nanmean(f[:,reg],axis=1);ok=np.isfinite(hm)&np.isfinite(hl);hm=hm[ok];hl=hl[ok]
    o=call(hm,hl)
    if o is None:continue
    nul=[call(rng.permutation(hm),hl)["p"]<0.05 for _ in range(200)]
    o.update(idx=j,gene=r.gene,ncpg=int(reg.sum()),null_rate=round(float(np.mean(nul)),3));rows.append(o);print({k:(round(v,4) if isinstance(v,float) else v) for k,v in o.items()},flush=True)
pd.DataFrame(rows).to_csv(CA+"proto403_INTERNAL.csv",index=False);print("done")
