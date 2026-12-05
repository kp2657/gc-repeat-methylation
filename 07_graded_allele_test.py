# 07: graded flank-methylation vs allele-length test (allele level), all variable loci or a subset. See project doc on the graded test.
# Allele assignment as 05/meth_outlier_alleles: persons with >=3 reads per haplotype and >=5 CpGs per flank; homozygous (long-short<=0) contribute both haplotypes at length L; confident hets (long-short>3 units) contribute long and short separately.
# Primary: binomial GLM  (methylated CpG calls / CpG calls) ~ rank-standardized length, weights = CpG calls (quasi-binomial scale), SE clustered by person.  Secondary: paired test on confident hets (longer vs shorter haplotype).
import os,sys,time,json; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy import stats
H=os.path.expanduser("~"); P=IN+"trgt_parsed/"; A=H+"/cohort_v2/arrays/"; AR=H+"/cohort_v2/arrays_roi/"; HL=H+"/cohort_v2/arrays_hp_len/"; GAP=3; MINR=3; MINC=5; MINN=200
which=os.environ.get("LOCI","jadhav"); outname=os.environ.get("OUTNAME","graded_allele_jadhav.csv")
pers=[l.strip() for l in open(H+"/trgt_parsed/persons.txt")]; spers=[l.strip() for l in open(A+"persons.txt")]; si={p:i for i,p in enumerate(spers)}; sel=np.array([si[p] for p in pers]); npers=len(pers)
ld=lambda f: np.load(f,mmap_mode="r")[sel]
l1=ld(HL+"l1.npy"); l2=ld(HL+"l2.npy"); n1=ld(A+"n1.npy"); n2=ld(A+"n2.npy"); m1=ld(AR+"fm1.npy"); m2=ld(AR+"fm2.npy"); c1=ld(AR+"fc1.npy"); c2=ld(AR+"fc2.npy")
Lg=np.load(P+"long_len_loci_major.npy",mmap_mode="r"); Sh=np.load(P+"short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]; mlen=np.array([len(b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0]) for b in bed])
if which=="jadhav":
    J=json.load(open(H+"/trgt_s1_parsed/map_out.json"))["jadhav"]; mask=np.load(H+"/trgt_s1_parsed/adv_mask_final.npy"); rank=np.cumsum(mask)-1; lit=["BCL2L11","FMR1","AFF2","TMEM185A"]
    todo=[(r[0],int(rank[r[6]])) for r in J if r[5]==1 and r[6]>=0 and mask[r[6]] and r[0] not in lit]
else:
    v=pd.read_csv(OUT+"fig1/variable_repeat_flags.csv"); oc=pd.read_csv(OUT+"fig1/outlier_calls_v4.csv"); todo=[("idx%d"%j,int(j)) for j in oc.idx.values]
def alleles(j):
    L=np.asarray(Lg[j],float)/mlen[j]; S=np.asarray(Sh[j],float)/mlen[j]; a=np.asarray(l1[:,j],float); b=np.asarray(l2[:,j],float); r1=np.asarray(n1[:,j]); r2=np.asarray(n2[:,j])
    cA=np.asarray(c1[:,j],float); cB=np.asarray(c2[:,j],float); mA=np.asarray(m1[:,j],float); mB=np.asarray(m2[:,j],float)
    okb=(r1>=MINR)&(r2>=MINR)&~np.isnan(a)&~np.isnan(b)&~np.isnan(L)&~np.isnan(S)&(cA>=MINC)&(cB>=MINC)
    gap=L-S; hom=okb&(gap<=0); conf=okb&(gap>GAP); longA=a>=b; pid=np.arange(npers)
    mlong=np.where(longA,mA,mB); clong=np.where(longA,cA,cB); mshort=np.where(longA,mB,mA); cshort=np.where(longA,cB,cA)
    ln=np.concatenate([L[hom],L[hom],L[conf],S[conf]]); mc=np.concatenate([mA[hom],mB[hom],mlong[conf],mshort[conf]]); cc=np.concatenate([cA[hom],cB[hom],clong[conf],cshort[conf]]); pp=np.concatenate([pid[hom],pid[hom],pid[conf],pid[conf]])
    paired=(L[conf],S[conf],(mlong[conf]/clong[conf]),(mshort[conf]/cshort[conf]))
    return ln,mc,cc,pp,paired
rows=[]; t0=time.time()
for name,j in todo:
    ln,mc,cc,pp,pr=alleles(j); N=len(ln); d=dict(locus=name,idx=j,n_alleles=N,n_distinct=int(len(np.unique(ln))) if N else 0)
    if N: d["nonmodal_freq"]=float(1-np.unique(np.round(ln,3),return_counts=True)[1].max()/N)
    if N<MINN or d["n_distinct"]<3: rows.append(d); continue
    g=cc>0; ln,mc,cc,pp=ln[g],mc[g],cc[g],pp[g]; frac=mc/cc; rk=stats.rankdata(ln)/len(ln); x=(rk-rk.mean())/rk.std()
    d["spearman"]=float(stats.spearmanr(ln,frac)[0]); d["mean_meth"]=float(frac.mean()); d["sd_len"]=float(np.std(ln))
    try:
        res=sm.GLM(frac,sm.add_constant(x),family=sm.families.Binomial(),var_weights=cc).fit(cov_type="cluster",cov_kwds={"groups":pp}); d["beta_rank"]=float(res.params[1]); d["se_rank"]=float(res.bse[1]); d["p_rank"]=float(res.pvalues[1])
        ex=ln-np.median(ln); res2=sm.GLM(frac,sm.add_constant(ex/max(np.std(ln),1e-9)),family=sm.families.Binomial(),var_weights=cc).fit(cov_type="cluster",cov_kwds={"groups":pp}); d["beta_sd_len"]=float(res2.params[1]); d["p_sdlen"]=float(res2.pvalues[1])
        d["delta_per_sd_len"]=float(np.polyval(np.polyfit(ln,frac,1),np.std(ln)+np.median(ln))-np.polyval(np.polyfit(ln,frac,1),np.median(ln)))
    except Exception as e: d["err"]=str(e)[:60]
    Lc,Sc,fl,fs=pr; ok=np.isfinite(fl)&np.isfinite(fs); d["n_het_pairs"]=int(ok.sum())
    if ok.sum()>=1:
        dm_=fl[ok]-fs[ok]; dl_=Lc[ok]-Sc[ok]; d["het_n"]=int(ok.sum()); d["het_sum_dm"]=float(dm_.sum()); d["het_sum_dm2"]=float((dm_**2).sum()); d["het_slope"]=float((dl_*dm_).sum()/(dl_**2).sum()); d["het_mean_dl"]=float(dl_.mean())
        hf=np.random.default_rng(j+1).random(len(dm_))<0.5
        for tag,mm in (("A",hf),("B",~hf)): d["het_sum_dm_"+tag]=float(dm_[mm].sum()); d["het_sum_dm2_"+tag]=float((dm_[mm]**2).sum()); d["het_n_"+tag]=int(mm.sum())
    if ok.sum()>=20:
        dm=fl[ok]-fs[ok]; dl=Lc[ok]-Sc[ok]; d["het_mean_diff"]=float(dm.mean()); d["het_p_sign"]=float(stats.wilcoxon(dm).pvalue) if np.any(dm!=0) else 1.0; d["het_spearman_dl_dm"]=float(stats.spearmanr(dl,dm)[0])
    rows.append(d)
    if len(rows)%25==0: print(len(rows),round(time.time()-t0),flush=True)
out=pd.DataFrame(rows); out.to_csv(OUT+"fig1/"+outname,index=False); print(out.round(4).to_string()[:6000]); print("done",round(time.time()-t0))