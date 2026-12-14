"""432 (tail-excess scan calls; flagged = rare-long haplotypes with window methylation >= scan threshold). Based on 421: 366: lead-SNP conditioning of the paired-scan calls. Outcome: person-level mean region methylation (both haps) over the called region; repeat term: indicator of the called top-k group (by longest allele); lead SNP = max |corr| with the outcome among +/-250 kb ACAF SNPs MAF>1% (M.geno); linear model with HC1 robust t, covariates age, sex, PC1-16. Criterion fixed (same as Fig 2): repeat z given SNP keeps sign of marginal z and |z|>5. env W,NW shard."""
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
_cc=pd.read_csv("outputs/cpg_all/fs430_pooled_calls_INTERNAL.csv")
called=pd.DataFrame(dict(idx=_cc.idx.astype(int),dir="gain",k=_cc.k.round().astype(int),rs=_cc.wlo,re=_cc.whi,rn=_cc.ncpg,kk=_cc.k.round().astype(int),chrom=_cc.chrom,qq=_cc.thr))
_fl=pd.read_csv("outputs/fig1/variable_repeat_flags.csv")[["bed_idx","s"]].rename(columns={"bed_idx":"idx"})
called=called.merge(_fl,on="idx",how="left");called["e"]=called["s"]
called=called[called.s.notna()].copy();called["s"]=called["s"].astype(int);called["e"]=called["e"].astype(int)
def fit(y,X):
    bb=np.linalg.lstsq(X,y,rcond=None)[0];e=y-X@bb;XtXi=np.linalg.inv(X.T@X);meat=(X*(e**2)[:,None]).T@X
    cov=XtXi@meat@XtXi*len(y)/(len(y)-X.shape[1]);return bb,bb/np.sqrt(np.diag(cov))
out="outputs/cpg_all/susie_ts_w%d_INTERNAL.csv"%W
done=set(zip(pd.read_csv(out).idx,pd.read_csv(out).dir)) if os.path.exists(out) else set()
res=list(pd.read_csv(out).to_dict("records")) if os.path.exists(out) else []
for n,r in enumerate(called.iloc[W::NW].itertuples()):
    j=int(r.idx)
    if (j,r.dir) in done: continue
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
        ix2,X2,Y2=b.build_XY(j);X2=np.asarray(X2,float);pm2={int(p):i for i,p in enumerate(ix2)}
        hp_=(uh%2).astype(int);ph=(uh//2).astype(int);pi2=np.array([pm2.get(int(p),-1) for p in ph])
        okh2=(pi2>=0)&np.isfinite(hm);hlh=np.full(len(uh),np.nan);hlh[okh2]=X2[pi2[okh2],hp_[okh2]];okh2=okh2&np.isfinite(hlh)
        hok=np.isfinite(hlh);_u,_cn=np.unique(hlh[hok],return_counts=True);_cl=_u[_cn>=20]
        isC_=hok&np.isin(hlh,_cl);isR_=hok&(~isC_)&(hlh>(_cl.max() if len(_cl) else np.inf))
        thr=float(r.qq);fl=isR_&(hm>=thr)
        x=np.zeros(len(pers));np.add.at(x,ph[fl],1.0)
        xo_=x.copy();rec["nflag"]=int(fl.sum())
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
        xo=xo_;ll=np.log10(np.clip(lg,1,None))
        Cc=np.column_stack([np.ones(ok2.sum()),COV[ok2]])
        Xall=np.column_stack([x[ok2],xo[ok2],ll[ok2],Gs]).astype(np.float64)
        Xall=np.apply_along_axis(lambda v:M.prep_resid(Cc,v),0,Xall);yr=M.prep_resid(Cc,yy)
        sd_=Xall.std(0);good=sd_>1e-8;Xall=Xall[:,good]/sd_[good]
        nm2=np.concatenate([["REP_topk","REP_outlier","REP_len"],nm])[good];yr=(yr-yr.mean())/yr.std()
        pip,sets,nact=M.susie(Xall.astype(np.float32),yr.astype(np.float32))
        isrep=np.array([str(q).startswith("REP_") for q in nm2])
        rec.update(pip_rep=float(min(1.0,pip[isrep].sum())),pip_topk=float(pip[nm2=="REP_topk"].sum()),pip_outl=float(pip[nm2=="REP_outlier"].sum()),top_snp_pip=float(pip[~isrep].max()) if (~isrep).any() else np.nan,n_cs=len(sets),nsnp=int((~isrep).sum()),n_ok=int(ok2.sum()),kk=int(r.kk))
        rec["rep_in_cs"]=int(sum(1 for q in sets if any(isrep[i] for i in q)))
    except Exception as e: rec["note"]=(rec.get("note","")+"|"+repr(e)[:70])
    res.append(rec)
    if n%3==0: pd.DataFrame(res).to_csv(out,index=False)
pd.DataFrame(res).to_csv(out,index=False);print("DONE",flush=True)
