"""412: collate the 407 full scan: BH FDR across tested loci; effect size for calls (flagged haplotypes vs common-allele methylation in the de novo window); confirmed-Jadhav status; funnel counts. Writes fs407_all_INTERNAL.csv, fs407_calls_INTERNAL.csv."""
import sys,os,glob,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(HERE);sys.argv=["x","0","16"]
exec(open("410_load407.py").read())
s=open("406_denovo_best3.py").read();exec(s[:s.index("rng=np.random.default_rng(15)")])
d,other=load407();d=d.drop_duplicates("idx").reset_index(drop=True)
n=len(d);p=d.p.values;o=np.argsort(p);cum=np.minimum.accumulate((p[o]*n/np.arange(1,n+1))[::-1])[::-1];bh=np.empty(n);bh[o]=np.minimum(cum,1);d["q_bh"]=bh
d.to_csv(CA+"fs407_all_INTERNAL.csv",index=False)
tot=len(pd.read_pickle("/home/jupyter/paired2_all.pkl")[["idx","chrom"]].drop_duplicates("idx").query("chrom not in ['chrX','chrY','chrM']"))
nskip=sum(1 for x in other if x[1]=="skip");nerr=len(other)-nskip
print("loci total",tot,"scanned ok",n,"skip",nskip,"err",nerr);print("p<=0.05",int((d.p<=.05).sum()),"BH q<0.05",int((d.q_bh<.05).sum()),"BH q<0.10",int((d.q_bh<.10).sum()))
calls=d[d.q_bh<0.05].copy();eff=[]
for _,r in calls.iterrows():
    j=int(r.idx)
    try:
        up,hl,A,G,Ll,f=prep3(j);hl=np.asarray(hl,float);isC,isR=sets(hl);reg=(up>=r.wlo)&(up<=r.whi);hm=np.nanmean(f[:,reg],axis=1);ok=np.isfinite(hm)
        thrq=np.quantile(hm[isC&ok],r.q);top=isR&ok&(hm>thrq)
        eff.append(dict(idx=j,nflag=int(top.sum()),delta=float(np.mean(hm[top])-np.median(hm[isC&ok])),flag_med_len=float(np.median(hl[top])),flag_max_len=float(hl[top].max()),common_max_len=float(hl[isC].max()),common_med_hm=float(np.median(hm[isC&ok])),flag_med_hm=float(np.median(hm[top]))))
    except Exception as e:eff.append(dict(idx=j,nflag=-1))
calls=calls.merge(pd.DataFrame(eff),on="idx",how="left");calls.to_csv(CA+"fs407_calls_INTERNAL.csv",index=False)
J=pd.read_csv(CA+"jadhav_route_M_check_INTERNAL.csv");J=J[J.idx.notna()].copy();J["idx"]=J.idx.astype(int)
conf=["AFF3","PCMTD2","C11orf80","DIP2B","FAM193B","FRA10AC1","LINGO3","DPYSL4"]
m=J[J.gene.isin(conf)][["idx","gene"]].merge(d[["idx","p","q_bh","stat","ncpg","q","k","exp"]],on="idx",how="left")
print(m.round(4).to_string(index=False))
print("calls",len(calls),"median delta",round(float(calls.delta.median()),3),"median nflag",float(calls.nflag.median()),"median ncpg",float(calls.ncpg.median()))
print(calls.sort_values("stat",ascending=False).head(12)[["idx","chrom","p","stat","ncpg","q","k","exp","nflag","delta","flag_max_len"]].round(3).to_string(index=False))
