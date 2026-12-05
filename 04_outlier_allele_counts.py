# 04: how many outlier loci have enough outlier alleles to test methylation (allele counts only; methylation coverage not yet applied).
# Outlier alleles = alleles >= 10x the 90th percentile (ratio rule) OR alleles beyond the largest empty gap above the median (gap rule, only if gap >= 10x bulk spread). Lengths in bp.
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT,THRESH
import numpy as np,pandas as pd
P=IN+"trgt_parsed/"; Lg=np.load(P+"long_len_loci_major.npy",mmap_mode="r"); Sh=np.load(P+"short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]; mlen=np.array([len(b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0]) for b in bed])
oc=pd.read_csv(OUT+"fig1/outlier_calls_v4.csv"); vf=pd.read_csv(OUT+"fig1/variable_repeat_flags.csv"); fin=pd.read_csv(IN+"final_outlier_calls.csv")
vmask=vf.variable.values[fin.idx.values].astype(bool); oc["variable"]=vmask; oc=oc[oc.variable&oc.outlier].copy(); print("outlier loci (variable, >=1000 alleles):",len(oc))
rows=[]
for j,rr,gr in zip(oc.idx.values,oc.ratio_rule.values,oc.gap_rule.values):
    a=np.concatenate([np.asarray(Lg[j],float),np.asarray(Sh[j],float)]); a=a[np.isfinite(a)&(a>0)]
    p90=np.percentile(a,90); med=np.median(a); q1,q3=np.percentile(a,[25,75]); sc=max(q3-q1,mlen[j]); u=np.unique(a[a>med])
    kr=int((a>=THRESH*p90).sum()) if rr else 0
    kg=0
    if gr and len(u)>=2:
        v=np.concatenate([[med],u]); d=np.diff(v); i=int(d.argmax()); kg=int((a>=u[i]).sum())
    m=((a>=THRESH*p90) if rr else np.zeros(len(a),bool)); 
    if kg: m=m|(a>=u[i])
    rows.append((j,len(a),bool(rr),bool(gr),kr,kg,int(m.sum())))
c=pd.DataFrame(rows,columns=["idx","n_alleles","ratio_rule","gap_rule","k_ratio","k_gap","k_union"])
mc=pd.read_pickle(IN+"merged_catalog2.pkl")[["idx","chrom","start_0based","end_1based","GencodeGeneRegion"]]; Q=pd.read_csv(OUT+"fig1/locus_promoter_island.csv"); Q["chrom"]=Q.chrom.astype(str); mc["chrom"]=mc.chrom.astype(str)
mc=mc.merge(Q,how="left",on=["chrom","start_0based","end_1based"]); mc["neither"]=~(mc.island_intersect.fillna(False).astype(bool)|mc.promoter_intersect.fillna(False).astype(bool))
c=c.merge(mc[["idx","GencodeGeneRegion","island_intersect","promoter_intersect","neither"]],on="idx",how="left"); c["intergenic_gencode"]=c.GencodeGeneRegion.eq("intergenic")
c.to_csv(OUT+"fig1/outlier_allele_counts.csv",index=False)
for nm,sub in [("all outlier loci",c),("neither promoter nor island",c[c.neither==True]),("GENCODE intergenic",c[c.intergenic_gencode])]:
    print(nm,len(sub),"median k",float(sub.k_union.median()),"| >=1:",int((sub.k_union>=1).sum()),">=3:",int((sub.k_union>=3).sum()),">=5:",int((sub.k_union>=5).sum()),">=10:",int((sub.k_union>=10).sum()),">=20:",int((sub.k_union>=20).sum()))
print("by rule (k>=5): ratio-only",int(((c.k_ratio>=5)&~c.gap_rule).sum()),"gap-only",int(((c.k_gap>=5)&~c.ratio_rule).sum()),"both",int(((c.ratio_rule&c.gap_rule)&(c.k_union>=5)).sum()))
print("k quantiles",c.k_union.quantile([.1,.25,.5,.75,.9]).to_dict())