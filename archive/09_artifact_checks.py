# 09: artifact checks for the paired (longer vs shorter haplotype) graded methylation signal, on the loci tested in 08.
# Checks: (a) does the longer haplotype carry different CpG-call counts or read counts, and does adjusting for those remove the effect; (b) does the signal depend on motif CpG content (tract-CpG leakage into the flank window); (c) sign/dose structure.
import os,sys,time; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT
import numpy as np,pandas as pd
from scipy import stats
H=os.path.expanduser("~"); A=H+"/cohort_v2/arrays/"; AR=H+"/cohort_v2/arrays_roi/"; HL=H+"/cohort_v2/arrays_hp_len/"; P=IN+"trgt_parsed/"; GAP=3; MINR=3; MINC=5; t0=time.time()
pers=[l.strip() for l in open(H+"/trgt_parsed/persons.txt")]; spers=[l.strip() for l in open(A+"persons.txt")]; si={p:i for i,p in enumerate(spers)}; sel=np.array([si[p] for p in pers])
ld=lambda f: np.load(f,mmap_mode="r")[sel]
l1=ld(HL+"l1.npy"); l2=ld(HL+"l2.npy"); n1=ld(A+"n1.npy"); n2=ld(A+"n2.npy"); m1=ld(AR+"fm1.npy"); m2=ld(AR+"fm2.npy"); c1=ld(AR+"fc1.npy"); c2=ld(AR+"fc2.npy")
Lg=np.load(P+"long_len_loci_major.npy",mmap_mode="r"); Sh=np.load(P+"short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]; mot=[b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0] for b in bed]; mlen=np.array([len(m) for m in mot])
cpgm=np.array([("CG" in (m+m[0])) for m in mot])
cal=pd.read_csv(OUT+"fig1/graded_calibrated.csv"); rows=[]
for k,j in enumerate(cal.idx.values):
    L=np.asarray(Lg[j],float)/mlen[j]; S=np.asarray(Sh[j],float)/mlen[j]; a=np.asarray(l1[:,j],float); b=np.asarray(l2[:,j],float); r1=np.asarray(n1[:,j],float); r2=np.asarray(n2[:,j],float)
    cA=np.asarray(c1[:,j],float); cB=np.asarray(c2[:,j],float); mA=np.asarray(m1[:,j],float); mB=np.asarray(m2[:,j],float)
    ok=(r1>=MINR)&(r2>=MINR)&~np.isnan(a)&~np.isnan(b)&~np.isnan(L)&~np.isnan(S)&(cA>=MINC)&(cB>=MINC)&((L-S)>GAP); longA=a>=b
    cl=np.where(longA,cA,cB)[ok]; cs=np.where(longA,cB,cA)[ok]; rl=np.where(longA,r1,r2)[ok]; rs=np.where(longA,r2,r1)[ok]; fl=(np.where(longA,mA,mB)/np.where(longA,cA,cB))[ok]; fs=(np.where(longA,mB,mA)/np.where(longA,cB,cA))[ok]; dl=(L-S)[ok]
    n=len(dl); d=dict(idx=j,n=n,cpg_motif=bool(cpgm[j]))
    if n>=50:
        dm=fl-fs; dc=cl-cs; dr=rl-rs; d["mean_dm"]=dm.mean(); d["mean_dc"]=dc.mean(); d["mean_cpg_long"]=cl.mean(); d["mean_cpg_short"]=cs.mean(); d["mean_dr"]=dr.mean()
        X=np.column_stack([np.ones(n),dc,dr]); 
        try:
            beta,res,rk,_=np.linalg.lstsq(X,dm,rcond=None); e=dm-X@beta; s2=(e@e)/(n-3); cov=s2*np.linalg.inv(X.T@X); d["eff_adj"]=beta[0]; d["z_adj"]=beta[0]/np.sqrt(cov[0,0]); d["b_dc"]=beta[1]; d["z_dc"]=beta[1]/np.sqrt(cov[1,1]); d["b_dr"]=beta[2]; d["z_dr"]=beta[2]/np.sqrt(cov[2,2])
        except Exception: pass
        sm=dl<=np.median(dl); 
        if sm.sum()>=30 and (~sm).sum()>=30: d["dm_small_dl"]=dm[sm].mean(); d["dm_large_dl"]=dm[~sm].mean(); d["mean_dl_small"]=dl[sm].mean(); d["mean_dl_large"]=dl[~sm].mean()
    rows.append(d)
    if (k+1)%500==0: print(k+1,round(time.time()-t0),flush=True)
r=pd.DataFrame(rows).merge(cal[["idx","locus","eff","z","q"]],on="idx"); r.to_csv(OUT+"fig1/artifact_checks.csv",index=False)
lam=lambda x: float(np.median(x**2)/0.4549); t=r.dropna(subset=["z_adj"]); print("loci",len(t))
print("lambda z raw %.2f | after adjusting for dCpG and dReads %.2f"%(lam(t.z),lam(t.z_adj)))
print("mean CpG calls long %.1f vs short %.1f; share of loci with mean dCpG>0: %.3f; |z_dc|>3 in %.3f; |z_dr|>3 in %.3f"%(t.mean_cpg_long.mean(),t.mean_cpg_short.mean(),(t.mean_dc>0).mean(),(t.z_dc.abs()>3).mean(),(t.z_dr.abs()>3).mean()))
hit=(t.q<0.05)&(t.eff.abs()>=0.02); print("hits (q<.05,|eff|>=.02):",int(hit.sum()),"| keep |adj eff|>=0.02 and same sign:",int((hit&(t.eff_adj.abs()>=0.02)&(np.sign(t.eff_adj)==np.sign(t.eff))).sum()),"| corr raw eff vs adj eff (all loci): %.3f"%np.corrcoef(t.eff,t.eff_adj)[0,1])
for nm,g in (("CpG-containing motif",t[t.cpg_motif]),("no CpG in motif",t[~t.cpg_motif])):
    h=(g.q<0.05)&(g.eff.abs()>=0.02); print("%-22s loci %4d | hit rate %.3f | mean eff %+.4f | frac p<.05 %.3f | lambda %.2f | adj lambda %.2f"%(nm,len(g),h.mean(),g.eff.mean(),(2*stats.norm.sf(g.z.abs())<0.05).mean(),lam(g.z),lam(g.z_adj)))
u=t.dropna(subset=["dm_small_dl"]); print("dose: mean dm for pairs with small dl %.4f (dl %.1f) vs large dl %.4f (dl %.1f); loci where large>small: %.3f"%(u.dm_small_dl.mean(),u.mean_dl_small.mean(),u.dm_large_dl.mean(),u.mean_dl_large.mean(),(u.dm_large_dl>u.dm_small_dl).mean()))
print("sign: share positive among hits %.3f; among all q<.05 %.3f"%((hit&(t.eff>0)).sum()/max(hit.sum(),1),((t.q<0.05)&(t.eff>0)).sum()/max((t.q<0.05).sum(),1)))
print("done",round(time.time()-t0))