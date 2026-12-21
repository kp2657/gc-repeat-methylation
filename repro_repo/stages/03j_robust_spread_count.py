
import os,numpy as np,pandas as pd
H=os.path.expanduser("~/a0_full/")
O=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/")
sc=pd.read_csv(H+"screen_supported.csv"); a1=np.load(H+"a0/a1.npy",mmap_mode="r"); a2=np.load(H+"a0/a2.npy",mmap_mode="r")
iqr=np.full(len(sc),np.nan); mad=np.full(len(sc),np.nan)
for n,(i,r) in enumerate(sc.iterrows()):
    if r.n_alleles<=0: continue
    j=int(r.bed_idx); x=np.concatenate([np.asarray(a1[j],float),np.asarray(a2[j],float)]); x=x[x>0]/r.motif_len
    if len(x)<10: continue
    q1,q3=np.percentile(x,[25,75]); iqr[i]=(q3-q1)/1.349
    mad[i]=1.4826*np.median(np.abs(x-np.median(x)))
    if n%10000==0: print(n,flush=True)
sc["sigma_iqr"]=iqr; sc["sigma_mad"]=mad
sc[["bed_idx","sd_units","tukey_frac","n_support","variable","outlier","sigma_iqr","sigma_mad"]].to_csv(O+"robust_spread_per_locus_2026-12-16.csv",index=False)
sup=sc.n_support>=4; tail=sc.tukey_frac>=0.002; sd=sc.sd_units>=1
loc=sc.variable.astype(bool); out=sc.outlier.astype(bool)
def rep(name,v):
    print(name,"variable",int(v.sum()),"overlap_locked",int((v&loc).sum()),"gained",int((v&~loc).sum()),"lost",int((~v&loc).sum()),"also_outlier",int((v&out).sum()),flush=True)
print("locked flag",int(loc.sum()),"rebuilt SD-or-tail",int(((sd|tail)&sup).sum()),"outlier",int(out.sum()))
print("locked decomposition: SD only",int((sd&~tail&sup).sum()),"both",int((sd&tail&sup).sum()),"tail only",int((~sd&tail&sup).sum()))
for k,s in [("iqr",sc.sigma_iqr),("mad",sc.sigma_mad)]:
    rep(k+" robust-spread-only (no tail)",(s>=1)&sup)
    rep(k+" robust-spread OR tail",((s>=1)|tail)&sup)
rep("tail only (no spread)",tail&sup)
rep("SD only (no tail)",sd&sup)
print("DONE",flush=True)
