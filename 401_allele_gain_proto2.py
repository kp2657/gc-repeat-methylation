"""401: allele-level gain caller with no group size and no Fig 1 outlier definition. Flag haplotypes with window methylation > median + 3 robust SD (locus-wide); call locus if >=3 flagged and flagged haplotypes are longer (Mann-Whitney one-sided; null = shuffle methylation). Jadhav confirmed loci + shuffled negative control."""
import sys,os,glob
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(HERE);sys.argv=["x","0","16"]
src=open("378_effect_hapgroup.py").read();src=src[:src.index("from scipy.stats import rankdata as _rd")];exec(src)
from scipy.stats import mannwhitneyu
CA="outputs/cpg_all/"
J=pd.read_csv(CA+"jadhav_route_M_check_INTERNAL.csv");J=J[J.idx.notna()].copy();J["idx"]=J.idx.astype(int)
H=pd.concat([pd.read_csv(f) for f in glob.glob(CA+"hap5_s*_INTERNAL.csv")]).drop_duplicates("idx").set_index("idx")
conf=["AFF3","PCMTD2","C11orf80","DIP2B","FAM193B","FRA10AC1","LINGO3","DPYSL4"]
rng=np.random.default_rng(11)
def flagset(hm):
    med=np.median(hm);mad=max(1.4826*np.median(np.abs(hm-med)),0.02);return hm>med+3*mad
def stat(hm,hl):
    fl=flagset(hm);n=int(fl.sum())
    if n<3 or n>0.5*len(hm):return n,0.5,1.0
    u=mannwhitneyu(hl[fl],hl[~fl],alternative="greater");return n,float(u.statistic/(n*(len(hm)-n))),float(u.pvalue)
rows=[]
for _,r in J[J.gene.isin(conf)].iterrows():
    j=int(r.idx)
    if j not in H.index or pd.isna(H.loc[j].get("gain_rs")):rows.append(dict(idx=j,gene=r.gene,note="no window"));print(j,r.gene,"no window",flush=True);continue
    h=H.loc[j];up,hl,A,G,Ll,f=prep3(j);reg=(up>=h.gain_rs)&(up<=h.gain_re);hm=np.nanmean(f[:,reg],axis=1);ok=np.isfinite(hm)&np.isfinite(hl);hm=hm[ok];hl=hl[ok]
    n,auc,p=stat(hm,hl);fl=flagset(hm)
    nul=[stat(rng.permutation(hm),hl)[2]<0.05 for _ in range(200)]
    rows.append(dict(idx=j,gene=r.gene,nhap=len(hm),n_flag=n,auc=round(auc,3),p=p,flag_med_len=float(np.median(hl[fl])) if n else None,rest_med_len=float(np.median(hl[~fl])),null_call_rate=round(float(np.mean(nul)),3),cpgs=int(reg.sum())))
    print(rows[-1],flush=True)
pd.DataFrame(rows).to_csv(CA+"proto401_INTERNAL.csv",index=False);print("done")
