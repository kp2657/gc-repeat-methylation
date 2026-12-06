# 05: which outlier loci are eligible for a methylation test (flank methylation, 1 kb L+R), on the 3,423-locus Figure 1 set.
# Same allele/methylation assignment as the earlier meth_outlier_alleles.py: persons with >=3 reads per haplotype and >=5 CpGs per flank; homozygous (long-short <= 0) contribute both haplotypes,
# confident heterozygotes (long-short > 3 units, haplotype-ordered) contribute long and short allele separately. Outlier alleles = alleles >= the outlier threshold of the two drawn rules
# (min of 10x p90 if ratio rule, start of the largest empty gap if gap rule). NOTE: reads cohort_v2/arrays* (not yet copied into inputs/; large).
import os,sys,time; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT,THRESH
import numpy as np,pandas as pd
H=os.path.expanduser("~"); P=IN+"trgt_parsed/"; A=H+"/cohort_v2/arrays/"; AR=H+"/cohort_v2/arrays_roi/"; HL=H+"/cohort_v2/arrays_hp_len/"; GAP=3; MINR=3; MINC=5; t0=time.time()
pers=[l.strip() for l in open(H+"/trgt_parsed/persons.txt")]; spers=[l.strip() for l in open(A+"persons.txt")]; si={p:i for i,p in enumerate(spers)}; sel=np.array([si[p] for p in pers])
ld=lambda f: np.load(f,mmap_mode="r")[sel]
oc=pd.read_csv(OUT+"fig1/outlier_allele_counts.csv"); idxs=oc.idx.values
l1=ld(HL+"l1.npy"); l2=ld(HL+"l2.npy"); n1=ld(A+"n1.npy"); n2=ld(A+"n2.npy"); m1=ld(AR+"fm1.npy"); m2=ld(AR+"fm2.npy"); c1=ld(AR+"fc1.npy"); c2=ld(AR+"fc2.npy"); print("loaded",round(time.time()-t0),flush=True)
Lg=np.load(P+"long_len_loci_major.npy",mmap_mode="r"); Sh=np.load(P+"short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]; mlen=np.array([len(b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0]) for b in bed])
rows=[]
for j,rr,gr in zip(oc.idx.values,oc.ratio_rule.values,oc.gap_rule.values):
    Lb=np.asarray(Lg[j],float); Sb=np.asarray(Sh[j],float); allb=np.concatenate([Lb,Sb]); allb=allb[np.isfinite(allb)&(allb>0)]
    p90=np.percentile(allb,90); med=np.median(allb); q1,q3=np.percentile(allb,[25,75]); u=np.unique(allb[allb>med]); thr=np.inf
    if rr: thr=min(thr,THRESH*p90)
    if gr and len(u)>=2: v=np.concatenate([[med],u]); i=int(np.diff(v).argmax()); thr=min(thr,u[i])
    L=Lb/mlen[j]; S=Sb/mlen[j]; a=np.asarray(l1[:,j],float); b=np.asarray(l2[:,j],float); r1=np.asarray(n1[:,j]); r2=np.asarray(n2[:,j])
    cA=np.asarray(c1[:,j],float); cB=np.asarray(c2[:,j],float); mA=np.asarray(m1[:,j],float); mB=np.asarray(m2[:,j],float)
    okb=(r1>=MINR)&(r2>=MINR)&~np.isnan(a)&~np.isnan(b)&~np.isnan(L)&~np.isnan(S)&(cA>=MINC)&(cB>=MINC)
    methA=np.where(cA>=MINC,mA/np.maximum(cA,1),np.nan); methB=np.where(cB>=MINC,mB/np.maximum(cB,1),np.nan)
    gap=L-S; hom=okb&(gap<=0); conf=okb&(gap>GAP); longA=a>=b; m_long=np.where(longA,methA,methB); m_short=np.where(longA,methB,methA)
    ln=np.concatenate([L[hom],L[hom],L[conf],S[conf]]); me=np.concatenate([methA[hom],methB[hom],m_long[conf],m_short[conf]]); g=~np.isnan(me)&~np.isnan(ln); ln=ln[g]
    rows.append((j,len(ln),int((ln>=thr/mlen[j]-1e-9).sum())))
d=pd.DataFrame(rows,columns=["idx","N_meth","k_meth"]); d=oc.merge(d,on="idx"); d.to_csv(OUT+"fig1/outlier_methylation_eligibility.csv",index=False)
for nm,sub in [("all outlier loci",d),("neither promoter nor island",d[d.neither==True]),("GENCODE intergenic",d[d.intergenic_gencode==True])]:
    ok=sub[sub.N_meth>=200]; print(nm,len(sub),"| N_meth>=200:",len(ok),"| k_meth>=1:",int((ok.k_meth>=1).sum()),">=3:",int((ok.k_meth>=3).sum()),">=5:",int((ok.k_meth>=5).sum()),">=10:",int((ok.k_meth>=10).sum()),">=20:",int((ok.k_meth>=20).sum()))
print("done",round(time.time()-t0))