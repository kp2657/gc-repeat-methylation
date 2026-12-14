"""310: Fig 3 lead-SNP conditioning of the methylation-first hits (enrich135_all, BH<0.05, autosomes).
Outcome: person called (any outlier call) at the locus (run133d_all_calls). Repeat term: long-allele tail indicator at the level (0.90/0.95/0.99/0.999)
with the largest marginal |z| (choice made on the marginal fit only). Lead SNP = max |corr| with called status among +/-250 kb ACAF SNPs MAF>1%.
Linear probability model (HC1 robust t), covariates age, sex, PC1-16. Criterion (fixed 2026-12-08, same as Fig 2): repeat z given SNP keeps sign of marginal z and |z|>=5. Loci with <10 called persons: not testable.
env W,NW shard. Output ~/fig3_cond_w<W>_INTERNAL.csv (internal: carrier counts <20)."""
import os,sys,importlib.util,numpy as np,pandas as pd,warnings
warnings.filterwarnings("ignore")
D=os.path.dirname(os.path.abspath(__file__))+"/";H=os.path.expanduser("~/");C=D+"outputs/cpg_all/"
W=int(os.environ.get("W","0"));NW=int(os.environ.get("NW","1"))
sp=importlib.util.spec_from_file_location("m108",D+"108b4_susie_f2.py");M=importlib.util.module_from_spec(sp);sp.loader.exec_module(M)
pers,COV,kf=M.setup();COV=(COV-np.nanmean(COV,0))/np.nanstd(COV,0)
Lg=np.load(H+"trgt_parsed/long_len_loci_major.npy",mmap_mode="r")
cat=pd.read_csv(D+"outputs/fig1/variable_repeat_flags.csv")[["bed_idx","chrom","s","e"]].rename(columns={"bed_idx":"idx"})
h=pd.read_csv(C+"enrich135_all_INTERNAL.csv");h=h[h.bh<0.05].merge(cat,on="idx")
h=h[h.chrom.astype(str).str.match(r"^chr([0-9]+)$")].sort_values("idx");loci=list(h.idx)[W::NW]
calls=pd.read_csv(C+"run133d_all_calls_INTERNAL.csv",usecols=["idx","person"]);calls=calls[calls.idx.isin(loci)]
row={int(p):i for i,p in enumerate(pers)}
out=H+"fig3_cond_w%d_INTERNAL.csv"%W;done=set(pd.read_csv(out).idx) if os.path.exists(out) else set();res=[]
def fit(y,X):
    """linear probability model with HC1 robust SE (logistic separates when the tail indicator predicts calling)"""
    b=np.linalg.lstsq(X,y,rcond=None)[0];e=y-X@b;XtXi=np.linalg.inv(X.T@X);meat=(X*(e**2)[:,None]).T@X
    cov=XtXi@meat@XtXi*len(y)/(len(y)-X.shape[1]);return b,b/np.sqrt(np.diag(cov))
for n,j in enumerate(loci):
    if j in done: continue
    r=h[h.idx==j].iloc[0];rec=dict(idx=j,chrom=r.chrom,note="")
    cp=calls[calls.idx==j].person.astype(int).values;rr=[int(p) for p in cp if 0<=p<len(pers)]  # run133d person = row index into pers
    y=np.zeros(len(pers));y[list(set(rr))]=1;lg=np.asarray(Lg[int(j)],float)
    ok=np.isfinite(lg)&np.isfinite(COV).all(1);rec["ncalled"]=int(y[ok].sum());rec["nassessed"]=int(ok.sum())
    if rec["ncalled"]<10: rec["note"]="not_testable_lt10_called";res.append(rec);continue
    best=None
    for lv in (0.90,0.95,0.99,0.999):
        q=np.quantile(lg[ok],lv);x=(lg>q).astype(float)
        if x[ok].sum()<3: continue
        try: b,z=fit(y[ok],np.column_stack([np.ones(ok.sum()),x[ok],COV[ok]]))
        except Exception: continue
        if best is None or abs(z[1])>abs(best[3]): best=(lv,x,b[1],z[1])
    if best is None: rec["note"]="no_tail";res.append(rec);continue
    lv,x,bm,zm=best;rec.update(level=lv,ntail=int(x[ok].sum()),b_marg=bm,z_marg=zm)
    Gm,snps,note=M.geno(10000+j,int(str(r.chrom)[3:]),r.s,r.e,kf,pers)
    if Gm is None: rec["note"]="geno_"+str(note);res.append(rec);continue
    gf=np.isfinite(Gm).mean(1);ok2=ok&(gf>0.9)
    if ok2.sum()==0:
        colok=np.isfinite(Gm).mean(0)>=0.9;Gm=Gm[:,colok];snps=[s for s,c in zip(snps,colok) if c];gf=np.isfinite(Gm).mean(1);ok2=ok&(gf>0.9);rec["note"]="snpfilter"
    if ok2.sum()<1000 or Gm.shape[1]==0: rec["note"]+="|too_few";res.append(rec);continue
    Gs=Gm[ok2];cm=np.nanmean(Gs,0);Gs=np.where(np.isfinite(Gs),Gs,cm);sd=Gs.std(0);keep=sd>0;Gs=Gs[:,keep];nm=np.array(snps)[keep]
    yy=y[ok2];Z=(Gs-Gs.mean(0))/Gs.std(0);cor=np.abs(Z.T@(yy-yy.mean()))/len(yy)/yy.std();l=int(np.argmax(cor));s1=Gs[:,l]
    rec.update(lead=str(nm[l]),r_rep_snp=float(np.corrcoef(x[ok2],s1)[0,1]))
    try:
        b0,z0=fit(yy,np.column_stack([np.ones(ok2.sum()),x[ok2],COV[ok2]]));b1,z1=fit(yy,np.column_stack([np.ones(ok2.sum()),x[ok2],s1,COV[ok2]]))
        rec.update(b_marg2=b0[1],z_marg2=z0[1],b_given=b1[1],z_given=z1[1],z_snp_given=z1[2])
    except Exception as e: rec["note"]+="|fit_fail"
    res.append(rec)
    if len(res)%5==0 or n==len(loci)-1:
        pd.DataFrame(res).to_csv(out+".tmp",index=False)
        old=pd.read_csv(out) if os.path.exists(out) else pd.DataFrame()
        pd.concat([old,pd.DataFrame(res)]).drop_duplicates("idx",keep="last").to_csv(out,index=False);res=[];done=set(pd.read_csv(out).idx)
if res:
    old=pd.read_csv(out) if os.path.exists(out) else pd.DataFrame()
    pd.concat([old,pd.DataFrame(res)]).drop_duplicates("idx",keep="last").to_csv(out,index=False)
print("finished",W,len(loci))
