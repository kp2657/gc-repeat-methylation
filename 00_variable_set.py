import os,sys; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT,MINLEN
# 00: reproducible Variable-repeat set from the stage-1 TRGT statistics (1,500 genomes).
# Rule: SD of allele length >= 1 repeat unit, or > 5 Tukey-outlier alleles per 3,000, among the 89,753 screened repeats.
# 2026-12-02: variable also needs >= MINLEN distinct allele lengths (pooled long+short alleles, rounded to repeat units); stage-1 flag kept as variable_stage1.
# Output: fig1/variable_repeat_flags.csv (one row per locus of the long-read genotyped BED, in BED order).
import os,numpy as np,pandas as pd
H=os.path.expanduser("~"); C=OUT
z=np.load(IN+"trgt_s1_parsed/locus_stats_units_v2.npz"); L=pd.read_csv(IN+"trgt_s1_parsed/loci.tsv",sep=chr(9),header=None,names=["chrom","s","e","mot","i"])
sd=z["sd"]; no=z["nout"]; v0=z["valid"].astype(bool)
var=v0&((np.nan_to_num(sd)>=1)|(no>5))
bed=pd.read_csv(IN+"trgt_v2/adv12034.trgt.bed",sep=chr(9),header=None)
d={(a,b,c):i for i,(a,b,c) in enumerate(zip(bed[0],bed[1],bed[2]))}
L["bed_idx"]=[d.get((a,b,c),-1) for a,b,c in zip(L.chrom,L.s,L.e)]; inb=(L.bed_idx>=0).values
out=L[inb].assign(sd=sd[inb],nout=no[inb],variable=var[inb]).sort_values("bed_idx"); assert (out.bed_idx.values==np.arange(len(bed))).all()
Lg=np.load(IN+"trgt_parsed/long_len_loci_major.npy",mmap_mode="r"); Sh=np.load(IN+"trgt_parsed/short_len_loci_major.npy",mmap_mode="r")
mlen=np.array([len(str(b).split("MOTIFS=")[1].split(";")[0].split(",")[0]) for b in bed[3]])
nd=np.zeros(len(bed),int)
for j in range(len(bed)):
    a=np.concatenate([np.asarray(Lg[j],float),np.asarray(Sh[j],float)]); a=a[np.isfinite(a)&(a>0)]
    nd[j]=len(np.unique(np.round(a/mlen[j])))
out["variable_stage1"]=out.variable.values; out["nlen_distinct"]=nd[out.bed_idx.values]; out["variable"]=out.variable_stage1&(out.nlen_distinct>=MINLEN)
print("variable stage-1",int(out.variable_stage1.sum()),"| with >= MINLEN distinct lengths",int(out.variable.sum()))
os.makedirs(C+"fig1",exist_ok=True); out[["bed_idx","chrom","s","e","sd","nout","variable_stage1","nlen_distinct","variable"]].to_csv(C+"fig1/variable_repeat_flags.csv",index=False)
print("screened valid",int(v0.sum()),"| variable by rule",int(var.sum()),"| rule loci not in long-read BED",int((var&~inb).sum()),"| BED loci",len(bed),"| BED loci failing rule",int((~out.variable).sum()))
x=out[~out.variable]; print("BED loci failing rule: nout==5 & sd<1:",int(((x.nout==5)&(x.sd<1)).sum()),"of",len(x))
