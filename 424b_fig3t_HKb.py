# 269a Fig 2 H-K data: genomic feature enrichment of the final 230 vs the other variable repeats (11,258 minus final). Writes fig3s_HKgain_features_INTERNAL.csv
import os,sys,numpy as np,pandas as pd
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE)
from config import IN,OUT
from scipy.stats import fisher_exact
C=HERE+"outputs/cpg_all/";D=HERE+"outputs/run_2026-12-01/"
t=pd.read_csv(D+"taxonomy_final218_INTERNAL.csv").merge(pd.read_csv(D+"ndistinct_all_INTERNAL.csv")[["idx","nd"]],on="idx")
# background = all Fig 1 variable repeats (assessable step dropped 2026-12-06)
import glob as _g
_PP=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
_H=pd.concat([pd.read_csv(f,usecols=["idx"]) for f in _g.glob(_PP+"outputs/cpg_all/hap5_s*_INTERNAL.csv")])
_bd=pd.read_csv(_PP+"inputs/trgt_v2/adv12034.trgt.bed",sep=chr(9),header=None);OUTL=set(_H.idx.astype(int))&set(_bd.index[_bd[0].str.match(r"chr\d+$")])
_TST=set(pd.read_csv(C+"fs417_pooled_all_INTERNAL.csv").idx.astype(int));ass=t[(t.nd>=4)&t.idx.astype(int).isin(OUTL)&t.idx.astype(int).isin(_TST)];open(C+"fig3t_HKgain_nbase.txt","w").write(str(len(ass)));print("NBASE",len(ass));fin=pd.read_csv(C+"fig3_susie_p87x_merged_INTERNAL.csv");fin=fin[fin.final&(fin.dir=="gain")];assert fin.idx.isin(ass.idx).all();print("baseline outlier loci",len(ass),"final",len(fin));open(_PP+"outputs/cpg_all/fig3s_HKgain_nbase.txt","w").write(str(len(ass)))
bed=[l.rstrip().split("\t") for l in open(IN+"trgt_v2/adv12034.trgt.bed")]
ann=pd.read_csv(OUT+"fig1/screened_locus_features_gencode.csv")
key=pd.Series(range(len(ann)),index=pd.MultiIndex.from_arrays([ann.chrom,ann.start_0based]))
key=key[~key.index.duplicated()]
def find(i):
    c,p=bed[i][0],int(bed[i][1])
    for o in (0,-1,1):
        v=key.get((c,p+o),-1)
        if v>=0:return v
    return -1
ix=np.array([find(int(i)) for i in ass.idx]);ok=ix>=0;print("annotated",int(ok.sum()),"of",len(ass))
a2=ann.iloc[np.where(ok,ix,0)].reset_index(drop=True)
reg=a2.GencodeGeneRegion.fillna("intergenic").replace({"CDS":"Exon","exon":"Exon","promoter":"Promoter","5' UTR":"5′ UTR","3' UTR":"3′ UTR","intron":"Intron","intergenic":"Intergenic"}).values
isl=(pd.to_numeric(a2.cpgi_distance_bp,errors="coerce").fillna(1e9).values<=0);prom=(reg=="Promoter")
F={e:(reg==e)&ok for e in ["Promoter","5′ UTR","Exon","Intron","3′ UTR","Intergenic"]};F["CpG island"]=isl&ok;F["Prom. + island"]=prom&isl&ok
g=ass.idx.isin(fin.idx).values;rows=[]
for k,x in F.items():
    A=int((g&x).sum());B=int((g&~x).sum());Cc=int((~g&x).sum());Dd=int((~g&~x).sum())
    o,p=fisher_exact([[A,B],[Cc,Dd]]);orr=(A+.5)*(Dd+.5)/((B+.5)*(Cc+.5));se=np.sqrt(1/(A+.5)+1/(B+.5)+1/(Cc+.5)+1/(Dd+.5))
    rows.append(dict(feature=k,n_group=int(g.sum()),k_group=A,pct_group=100*A/g.sum(),n_other=int((~g).sum()),k_other=Cc,pct_other=100*Cc/(~g).sum(),OR=orr,lo=np.exp(np.log(orr)-1.96*se),hi=np.exp(np.log(orr)+1.96*se),p=p))
R=pd.DataFrame(rows);R["q"]=np.minimum(1,R.p*len(R)/R.p.rank());R.to_csv(C+"fig3s_HKgain_features_INTERNAL.csv",index=False);print(R.round(4).to_string(index=False))
