
import os,sys,importlib.util,numpy as np,pandas as pd
D="/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/";H=os.path.expanduser("~")+"/"
sys.argv=["x","0"]
sp=importlib.util.spec_from_file_location("m108",D+"108b4_susie_f2.py");M=importlib.util.module_from_spec(sp);sp.loader.exec_module(M)
pers,COV,kf=M.setup();t=pd.read_csv(M.OD+"targets.csv")
Lg=np.load(H+"trgt_parsed/long_len_loci_major.npy",mmap_mode="r");Sh=np.load(H+"trgt_parsed/short_len_loci_major.npy",mmap_mode="r")
def ols(X,y):
    X1=np.column_stack([np.ones(len(y)),X]);b,*_=np.linalg.lstsq(X1,y,rcond=None);r=y-X1@b;s2=r@r/(len(y)-X1.shape[1]);cov=s2*np.linalg.inv(X1.T@X1);return b[1:],b[1:]/np.sqrt(np.diag(cov)[1:])
ks=[int(x) for x in sys.argv_k] if hasattr(sys,"argv_k") else [int(x) for x in os.environ["KS"].split(",")]
rows=[];srows=[]
for k in ks:
    r=t.iloc[k];cs=str(r.chrom)[3:]
    a=M.load_y(k);y=np.full(len(pers),np.nan);y[a["p"]]=a["y"]
    lg=np.asarray(Lg[int(r.idx)],float);sh=np.asarray(Sh[int(r.idx)],float)
    Gm,snps,note=M.geno(k,int(cs),r.lo,r.hi,kf,pers)
    if (np.isfinite(Gm).mean(1)>0.9).sum()==0:
        colok=np.isfinite(Gm).mean(0)>=0.9;Gm=Gm[:,colok];snps=[s for s,c in zip(snps,colok) if c]
    ok=np.isfinite(y)&np.isfinite(lg)&np.isfinite(sh)&np.isfinite(COV).all(1)&(np.isfinite(Gm).mean(1)>0.9)
    Gs=Gm[ok];cm=np.nanmean(Gs,0);bad=~np.isfinite(cm);Gs=np.where(np.isfinite(Gs),Gs,cm);keep=(Gs.std(0)>0)&~bad;Gs=Gs[:,keep];nm=np.array(snps)[keep]
    C=np.column_stack([np.ones(ok.sum()),COV[ok]]);yy=y[ok];Lg_=lg[ok]
    p90=np.quantile(Lg_,0.9)
    codings={"sum":Lg_+sh[ok],"long":Lg_}
    for m in (2,4,8): codings["carrier_%dx"%m]=(Lg_>=m*p90).astype(float)
    yr=M.prep_resid(C,yy);yr=(yr-yr.mean())/yr.std()
    Gr=np.apply_along_axis(lambda v:M.prep_resid(C,v),0,Gs);Gr=Gr/Gr.std(0)
    cors=Gr.T@yr/len(yr);lead=int(np.argmax(np.abs(cors)))
    s=Gr[:,lead]
    for nmc,x in codings.items():
        n_pos=int((x>0).sum()) if nmc.startswith("carrier") else -1
        if x.std()==0: continue
        xr=M.prep_resid(C,x);xr=xr/xr.std()
        bm,tm=ols(xr[:,None],yr);bs,ts=ols(s[:,None],yr);bj,tj=ols(np.column_stack([xr,s]),yr)
        bsx,tsx=ols(np.column_stack([s,xr]),xr*0+yr)
        rows.append(dict(k=k,idx=int(r.idx),coding=nmc,ncarrier=n_pos,n=int(ok.sum()),p90=p90,lead=nm[lead],r_rep_snp=float(np.corrcoef(xr,s)[0,1]),
            rep_marg_t=float(tm[0]),snp_marg_t=float(ts[0]),rep_t_given_snp=float(tj[0]),rep_b_given_snp=float(bj[0]),snp_t_given_rep=float(tj[1]),snp_b_given_rep=float(bj[1]),rep_b_marg=float(bm[0]),snp_b_marg=float(bs[0])))
    try:
        reps=[(n_,x_) for n_,x_ in codings.items() if x_.std()>0]
        Xs=[M.prep_resid(C,x_) for n_,x_ in reps]
        Xr=np.column_stack(Xs+[Gr]);Xr=Xr/Xr.std(0)
        pip,sets,nact=M.susie(Xr.astype(np.float32),yr.astype(np.float32))
        nrep=len(reps);rp=pip[:nrep]
        d_=dict(k=k,idx=int(r.idx),pip_rep=float(min(1.0,rp.sum())),top_snp_pip=float(pip[nrep:].max()),n_cs=len(sets),rep_in_cs=int(sum(1 for q in sets if any(i<nrep for i in q))),nsnp=int(Gr.shape[1]),n=int(ok.sum()))
        for (n_,_),p_ in zip(reps,rp): d_["pip_"+n_]=float(p_)
        srows.append(d_)
    except Exception as e: srows.append(dict(k=k,idx=int(r.idx),note=repr(e)[:80]))
    pd.DataFrame(srows).to_csv(os.environ["SUSIEOUT"],index=False)
    print(k,"done",flush=True)
pd.DataFrame(rows).to_csv(os.environ.get("OUTF","/home/jupyter/two_way_INTERNAL.csv"),index=False)
open("/home/jupyter/two_way_done","w").write("ok")

pd.DataFrame(srows).to_csv(os.environ["SUSIEOUT"],index=False)
