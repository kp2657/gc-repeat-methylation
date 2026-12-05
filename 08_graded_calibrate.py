# 08: calibrate the paired (within-person, longer vs shorter haplotype) graded test from 07 output graded_allele_all_v2.csv.
# 1) Permutation null: under H0 (length unrelated to methylation within a heterozygote) which haplotype is "longer" is exchangeable, so dm -> -dm with prob 1/2. Exact sign-flip variance of sum(dm) is sum(dm^2), so z = sum(dm)/sqrt(sum(dm^2)) (normal by CLT; persons independent).
# 2) Genome-wide drift: mu0 = median over tested loci of mean(dm); subtract it from every pair (sums adjusted exactly).
# 3) Effect floor: |adjusted mean(dm)| >= FLOOR (methylation fraction, longer minus shorter haplotype). Locus filter after Martin-Trujillo 2023 (>=3 alleles, nonmodal allele freq >= 0.1) plus >= 50 het pairs.
# Replication halves: pairs split at random (seeded) into A (discovery) and B (replication); locus replicates if B has the same sign and p<0.05.
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import OUT
import numpy as np,pandas as pd
from scipy import stats
FLOOR=0.02; MINHET=50
d=pd.read_csv(OUT+"fig1/graded_allele_all_v2.csv"); print("loci",len(d))
t=d[(d.n_alleles>=200)&(d.n_distinct>=3)&(d.nonmodal_freq>=0.1)&(d.het_n>=MINHET)].copy(); print("tested (N>=200, >=3 alleles, nonmodal>=0.1, het>=%d):"%MINHET,len(t))
t["mean_dm"]=t.het_sum_dm/t.het_n; mu0=float(np.median(t.mean_dm)); print("genome-wide drift mu0 (median mean dm) = %.5f; share of loci with mean dm>0: %.3f"%(mu0,(t.mean_dm>0).mean()))
def z(S,S2,n,mu): a=S-n*mu; b=S2-2*mu*S+n*mu*mu; return a/np.sqrt(b), a/n
t["z_raw"]=t.het_sum_dm/np.sqrt(t.het_sum_dm2); t["z"],t["eff"]=z(t.het_sum_dm,t.het_sum_dm2,t.het_n,mu0)
lam=lambda x: float(np.median(x**2)/0.4549)
print("lambda raw %.2f -> after drift subtraction %.2f; frac p<0.05 raw %.3f -> adjusted %.3f"%(lam(t.z_raw),lam(t.z),(2*stats.norm.sf(abs(t.z_raw))<0.05).mean(),(2*stats.norm.sf(abs(t.z))<0.05).mean()))
t["p"]=2*stats.norm.sf(abs(t.z)); o=np.argsort(t.p.values); p=t.p.values[o]; bh=np.minimum.accumulate((p*len(p)/(np.arange(len(p))+1))[::-1])[::-1]; q=np.empty(len(p)); q[o]=bh; t["q"]=q
for tag in "AB":
    t["zz"+tag],t["eff"+tag]=z(t["het_sum_dm_"+tag],t["het_sum_dm2_"+tag],t["het_n_"+tag],mu0); t["p"+tag]=2*stats.norm.sf(abs(t["zz"+tag]))
oA=np.argsort(t.pA.values); pa=t.pA.values[oA]; bhA=np.minimum.accumulate((pa*len(pa)/(np.arange(len(pa))+1))[::-1])[::-1]; qa=np.empty(len(pa)); qa[oA]=bhA; t["qA"]=qa
hit=(t.q<0.05)&(t.eff.abs()>=FLOOR); disc=(t.qA<0.05); rep=disc&(np.sign(t.effB)==np.sign(t.effA))&(t.pB<0.05)
print("BH q<0.05 (adjusted):",int((t.q<0.05).sum()),"| with |effect|>=%.2f:"%FLOOR,int(hit.sum()),"(pos %d, neg %d)"%(int((hit&(t.eff>0)).sum()),int((hit&(t.eff<0)).sum())))
print("discovery half q<0.05:",int(disc.sum()),"| replicate in B (same sign, p<0.05):",int(rep.sum()),"| same sign only: %.3f"%((np.sign(t.effB)==np.sign(t.effA))[disc].mean() if disc.sum() else float("nan")))
print("hits passing full set (q<0.05 all pairs, floor, and replicated):",int((hit&rep).sum()))
t.to_csv(OUT+"fig1/graded_calibrated.csv",index=False)
J=["ABCD3","FRA10AC1","DPYSL4","C11orf80","CBL","DIP2B","ELF1","XYLT1","SETD6","MYL12B","LINGO3","GIPC1","AFF3","NOP56","RALGAPA2","PCMTD2","ADARB1","CSNK1E","FAM193B","TBC1D7","FZD6","C9orf72"]
for _,r in t[t.locus.isin(J)].iterrows(): print("%-9s het %5d eff %+.3f z %+6.1f q %.0e floor %s"%(r.locus,r.het_n,r.eff,r.z,r.q,"Y" if abs(r.eff)>=FLOOR else "n"))
print("Jadhav tested/in filter:",int(t.locus.isin(J).sum()),"of",len(J))