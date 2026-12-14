"""366: lead-SNP conditioning of the paired-scan calls. Outcome: person-level mean region methylation (both haps) over the called region; repeat term: indicator of the called top-k group (by longest allele); lead SNP = max |corr| with the outcome among +/-250 kb ACAF SNPs MAF>1% (M.geno); linear model with HC1 robust t, covariates age, sex, PC1-16. Criterion fixed (same as Fig 2): repeat z given SNP keeps sign of marginal z and |z|>5. env W,NW shard."""
import os,sys,importlib.util,numpy as np,pandas as pd,warnings
warnings.filterwarnings("ignore")
W=int(os.environ.get("W","0"));NW=int(os.environ.get("NW","1"))
sys.argv=["x","0","16"]
src=open("344_cpgfirst_scan.py").read();src=src[:src.index("def scan_locus")];exec(src)
from collections import defaultdict
_gg=defaultdict(lambda: pd.DataFrame({"person":[],"hap":[]}));_gg.update(b.g);b.g=_gg
sp=importlib.util.spec_from_file_location("m108","108b4_susie_f2.py");M=importlib.util.module_from_spec(sp);sp.loader.exec_module(M)
pers,COV,kf=M.setup();COV=(COV-np.nanmean(COV,0))/np.nanstd(COV,0)
HH=os.path.expanduser("~/");Lg=np.load(HH+"trgt_parsed/long_len_loci_major.npy",mmap_mode="r")
called=pd.read_csv("outputs/cpg_all/paired_called_t35_INTERNAL.csv")
def fit(y,X):
    bb=np.linalg.lstsq(X,y,rcond=None)[0];e=y-X@bb;XtXi=np.linalg.inv(X.T@X);meat=(X*(e**2)[:,None]).T@X
    cov=XtXi@meat@XtXi*len(y)/(len(y)-X.shape[1]);return bb,bb/np.sqrt(np.diag(cov))
out="outputs/cpg_all/cond_paired_w%d_INTERNAL.csv"%W
done=set(pd.read_csv(out).idx) if os.path.exists(out) else set()
res=list(pd.read_csv(out).to_dict("records")) if os.path.exists(out) else []
for n,r in enumerate(called.iloc[W::NW].itertuples()):
    j=int(r.idx)
    if j in done: continue
    rec=dict(idx=j,dir=r.dir,k=int(r.k),note="")
    try:
        uh,up,f,hg,isal=matrix(j)
        reg=(up>=r.rs)&(up<=r.re);hm=np.nanmean(f[:,reg],axis=1);pr=(uh//2).astype(int)
        y=np.full(len(pers),np.nan);sm=np.zeros(len(pers));ct=np.zeros(len(pers))
        okh=np.isfinite(hm)&(pr>=0)&(pr<len(pers));np.add.at(sm,pr[okh],hm[okh]);np.add.at(ct,pr[okh],1)
        y[ct>0]=sm[ct>0]/ct[ct>0]
        lg=np.asarray(Lg[j],float)
        try:
            ix,X,Y=b.build_XY(j);ixi=np.asarray(ix).astype(int);Xm=np.nanmax(np.asarray(X,float),axis=1);mm=(ixi<len(lg))&np.isfinite(lg[np.minimum(ixi,len(lg)-1)])
            rec["rowchk"]=float(np.corrcoef(lg[ixi[mm]],Xm[mm])[0,1])
        except Exception as e: rec["rowchk"]=np.nan
        ok=np.isfinite(y)&np.isfinite(lg)&np.isfinite(COV).all(1)
        thr=np.sort(lg[ok])[-int(r.k)];x=(lg>=thr).astype(float)
        rec.update(ntop=int(x[ok].sum()),nassessed=int(ok.sum()))
        Gm,snps,note=M.geno(10000+j,int(str(r.chrom)[3:]),int(r.s),int(r.e),kf,pers)
        if Gm is None: rec["note"]="geno_"+str(note);res.append(rec);continue
        gf=np.isfinite(Gm).mean(1);ok2=ok&(gf>0.9)
        if ok2.sum()==0:
            colok=np.isfinite(Gm).mean(0)>=0.9;Gm=Gm[:,colok];snps=[s for s,c in zip(snps,colok) if c];gf=np.isfinite(Gm).mean(1);ok2=ok&(gf>0.9);rec["note"]="snpfilter"
        if ok2.sum()<1000 or Gm.shape[1]==0: rec["note"]+="|too_few";res.append(rec);continue
        Gs=Gm[ok2];cm=np.nanmean(Gs,0);Gs=np.where(np.isfinite(Gs),Gs,cm);sd=Gs.std(0);keep=sd>0;Gs=Gs[:,keep];nm=np.array(snps)[keep]
        yy=y[ok2];Z=(Gs-Gs.mean(0))/Gs.std(0);cor=np.abs(Z.T@(yy-yy.mean()))/len(yy)/yy.std();l=int(np.argmax(cor));s1=Gs[:,l]
        rec.update(lead=str(nm[l]),r_rep_snp=float(np.corrcoef(x[ok2],s1)[0,1]),r_snp_y=float(np.corrcoef(s1,yy)[0,1]))
        b0,z0=fit(yy,np.column_stack([np.ones(ok2.sum()),x[ok2],COV[ok2]]));b1,z1=fit(yy,np.column_stack([np.ones(ok2.sum()),x[ok2],s1,COV[ok2]]))
        rec.update(b_marg=b0[1],z_marg=z0[1],b_given=b1[1],z_given=z1[1],z_snp_given=z1[2])
    except Exception as e: rec["note"]+="|ERR "+repr(e)[:90]
    res.append(rec)
    if len(res)%5==0: pd.DataFrame(res).to_csv(out,index=False)
pd.DataFrame(res).to_csv(out,index=False)
print("done",W,len(res))
