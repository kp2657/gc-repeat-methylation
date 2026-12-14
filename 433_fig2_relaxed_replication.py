"""433: Fig 2 relaxed replication table from source outputs (replaces hand-run kernel cells).
detected = frozen list fig2_detected_relaxed_FROZEN_INTERNAL.csv (4,494 autosomal loci from the relaxed detection run; original generator not recovered);
eta tier = eta2p >= ETA; replication = >=3 ancestries with data (n>=6 alleles, >=4 persons), inverse-variance meta BH q<0.05, same sign in every ancestry with data (heterogeneity not a gate).
Writes outputs/cpg_all/fig2_rep_by_eta_loci_rebuilt_INTERNAL.csv and prints comparison with the existing table."""
import os,glob,numpy as np,pandas as pd
from scipy.stats import norm,chi2
from statsmodels.stats.multitest import multipletests
H=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");C=H+"outputs/cpg_all/";D=H+"outputs/run_2026-12-01/"
ETA=0.10;NMIN=6;PMIN=4;NANC=3
bed=[l.split("\t")[0] for l in open(H+"inputs/trgt_v2/adv12034.trgt.bed")]
Pm=pd.read_csv(C+"permscan_final_INTERNAL.csv").drop_duplicates("idx")
E=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(D+"eta226f_s*_INTERNAL.csv"))]).drop_duplicates("idx")
auto=lambda i:bed[i] not in ("chrX","chrY","chrM")
det=pd.read_csv(C+"fig2_detected_relaxed_FROZEN_INTERNAL.csv").drop_duplicates("idx");det=det[det.idx.map(auto)]  # frozen detected list from the detection stage (rule documented in docs; regeneration TODO)
print("detected autosomal",len(det))
A=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(C+"ancslope4_s*_INTERNAL.csv")+glob.glob(C+"ancslope_relax*_s*_INTERNAL.csv"))]).drop_duplicates("idx",keep="last").set_index("idx")
DS=dict(zip(Pm.idx,np.sign(Pm.sign)))  # detection direction from permscan; every ancestry must agree with it
def meta(r):
    b=[];s=[]
    for a in range(5):
        if r["n_%d"%a]>=NMIN and r["np_%d"%a]>=PMIN and np.isfinite(r["se_%d"%a]) and r["se_%d"%a]>0:b.append(r["beta_%d"%a]);s.append(r["se_%d"%a])
    b=np.array(b);s=np.array(s)
    if len(b)<1:return pd.Series(dict(nanc=0,p=np.nan,phet=np.nan,same=False))
    w=1/s**2;bm=(w*b).sum()/w.sum();z=bm*np.sqrt(w.sum());q=(w*(b-bm)**2).sum()
    return pd.Series(dict(nanc=len(b),p=2*norm.sf(abs(z)),phet=chi2.sf(q,len(b)-1) if len(b)>1 else np.nan,same=bool(len(set(np.sign(b)))==1 and np.sign(b[0])==DS.get(r.name,np.sign(b[0])))))
T=E[E.idx.isin(det.idx)][["idx","eta2p"]].copy()
print("eta2p>=%.2f"%ETA,int((T.eta2p>=ETA).sum()))
M=A.loc[A.index.intersection(T.idx)].apply(meta,axis=1).reset_index()
R=T.merge(M,on="idx",how="left");R["nanc"]=R.nanc.fillna(0).astype(int)
t=R[(R.nanc>=NANC)&np.isfinite(R.p)&(R.eta2p>=ETA)]
R["q"]=np.nan;R.loc[t.index,"q"]=multipletests(t.p.values,method="fdr_bh")[1]
R["rep"]=(R.nanc>=NANC)&(R.q<0.05)&R.same.fillna(False).astype(bool)&(R.eta2p>=ETA)
R.to_csv(C+"fig2_rep_by_eta_loci_rebuilt_INTERNAL.csv",index=False)
hi=R[R.eta2p>=ETA];print("eta>=0.10",len(hi),"testable(nanc>=3)",int((hi.nanc>=NANC).sum()),"replicated",int(hi.rep.sum()))
ref=pd.read_csv(C+"fig2_rep_by_eta_loci_INTERNAL.csv");rh=ref[ref.eta2p>=ETA]
print("existing: loci",len(ref),"eta>=0.10",len(rh),"testable",int((rh.nanc>=NANC).sum()),"rep",int(rh.rep.sum()))
m=R.merge(ref[["idx","rep","q"]],on="idx",suffixes=("","_ref"));print("overlap",len(m),"rep agree",float((m.rep==m.rep_ref).mean()))
