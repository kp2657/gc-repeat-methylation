"""400: prototype of allele-level gain calling. Group = Fig 1 outlier alleles (k_union longest haplotypes); gain flag = window methylation above the 99th percentile of the common alleles at that locus; locus P = binomial; negative control = shuffled methylation. Jadhav loci only."""
import sys,os,glob
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(HERE);sys.argv=["x","0","16"]
src=open("378_effect_hapgroup.py").read();src=src[:src.index("from scipy.stats import rankdata as _rd")];exec(src)
from scipy.stats import binom
CA="outputs/cpg_all/"
J=pd.read_csv(CA+"jadhav_route_M_check_INTERNAL.csv");J=J[J.idx.notna()].copy();J["idx"]=J.idx.astype(int)
H=pd.concat([pd.read_csv(f) for f in glob.glob(CA+"hap5_s*_INTERNAL.csv")]).drop_duplicates("idx").set_index("idx")
conf=["AFF3","PCMTD2","C11orf80","DIP2B","FAM193B","FRA10AC1","LINGO3","DPYSL4"]
rows=[];rng=np.random.default_rng(7)
def call(hm,hl,k):
    Ls=np.sort(hl)[::-1];k=max(1,min(int(k),len(Ls)-1));lg=hl>=Ls[k-1]
    p90=np.percentile(hl[~lg],90);cm=(~lg)&(hl<=p90)
    c99=np.percentile(hm[cm],99);p0=max((hm[cm]>c99).mean(),1.0/max(cm.sum(),1))
    m=int((hm[lg]>c99).sum());n=int(lg.sum());return m,n,float(binom.sf(m-1,n,p0)) if m>0 else 1.0,c99,int(cm.sum())
for _,r in J[J.gene.isin(conf)].iterrows():
    j=int(r.idx);h=H.loc[j] if j in H.index else None
    if h is None or pd.isna(h.get("gain_rs")):rows.append(dict(idx=j,gene=r.gene,note="no window in hap5"));print(j,r.gene,"no window",flush=True);continue
    up,hl,A,G,Ll,f=prep3(j);reg=(up>=h.gain_rs)&(up<=h.gain_re);hm=np.nanmean(f[:,reg],axis=1);ok=np.isfinite(hm)&np.isfinite(hl);hm=hm[ok];hl=hl[ok]
    k=int(kun.get(j,5));m,n,p,c99,nc=call(hm,hl,k)
    fp=np.mean([call(rng.permutation(hm),hl,k)[2]<0.05 for _ in range(200)])
    rows.append(dict(idx=j,gene=r.gene,k=k,n_long=n,n_flag=m,frac=round(m/max(n,1),2),c99=round(float(c99),2),n_common=nc,p=p,null_call_rate=round(float(fp),3),cpgs_in_win=int(reg.sum())))
    print(rows[-1],flush=True)
pd.DataFrame(rows).to_csv(CA+"proto400_INTERNAL.csv",index=False);print("done")
