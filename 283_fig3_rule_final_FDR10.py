# 283 Fig 3 allele classification rule (PROVISIONAL, FDR 10%): per-allele run scan over flank -> de novo region -> direction deferral to dominant reference
import os,sys,importlib.util,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE);os.chdir(HERE)
import numpy as np,pandas as pd
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
R7=pd.read_csv(h2.CA+"rule7_alleles_INTERNAL.csv");MARG=0.15;FL=1000;FDR=float(os.environ.get("FDR","0.10"));SUBF=0.5
def kad(row):
    best=0.0;cur=0.0;cs=-1;bs=-1;be=-1
    for i,v in enumerate(row):
        if v!=v: continue
        if cur<=0: cs=i;cur=0.0
        cur+=v
        if cur>best: best=cur;bs=cs;be=i
    return best,bs,be
def thr(sc,null,fdr):
    for t in np.sort(np.unique(sc)):
        n=(sc>=t).sum()
        if n>0 and (sc[null]>=t).sum()/n<=fdr: return t
    return None
PS=pd.read_csv(h2.CA+"permscan_final_INTERNAL.csv").set_index("idx");K=pd.read_csv(h2.CA+"run141_137k_all_calls_INTERNAL.csv");alle=[];summ=[]
for j in (1802,5395,4370,3083):
    r=R7[R7.idx==j].set_index("hapid");uh,up,nm,cov=h2.matrix(j)
    f=np.where(cov>=h2.MINCOV,nm/np.maximum(cov,1),np.nan);cs=(up>=-FL)&(up<=FL);F=f[:,cs];U=up[cs];p0=np.nanmedian(F,0)
    ok=np.isfinite(F).sum(1)>=0.5*F.shape[1];sc_=r.reindex(uh).seed_class.values;null=(sc_=="ref")
    cls=np.array(["unassessed"]*len(uh),dtype=object);cls[ok]="reference";sub=np.zeros(len(uh),bool);score=np.zeros(len(uh));sst=np.full(len(uh),np.nan);sen=np.full(len(uh),np.nan);tt={}
    kk=K[K.idx==j];kg=kk[kk.grp==int(kk.grp.mode()[0])];cf=np.array([((kg.start.values<=u_)&(kg.end.values>=u_)).mean() for u_ in up]);inw=np.where(cf>=0.5)[0]
    if len(inw)<5:
        w5=np.convolve(cf,np.ones(5),"valid");s0=int(np.argmax(w5));inw=np.arange(s0,s0+5)
    dom=float(np.nanmedian(np.nanmean(f[null&ok][:,inw],1)));print(j,"call window",int(up[inw].min()),int(up[inw].max()),"ncpg",len(inw),"dominant ref meth",round(dom,2),flush=True)
    cand={}
    for dn,sg in (("gain",1),("loss",-1)):
        D=sg*(F-p0[None,:])-MARG;res=np.array([kad(x) for x in D]);s=res[:,0];t=thr(s[ok],null[ok],FDR);tt[dn]=t
        if t is None: continue
        o=ok&(s>=t);a=res[o,1].astype(int);b=res[o,2].astype(int);cc=np.zeros(len(U))
        for x,y in zip(a,b): cc[x:y+1]+=1
        reg=U[cc>=0.5*max(o.sum(),1)];lo,hi=(reg.min(),reg.max()) if len(reg) else (np.nan,np.nan)
        m=(U>=lo)&(U<=hi);refmed=float(np.nanmedian(p0[m])) if m.any() else np.nan
        valid=(dom>0.5) if dn=="loss" else (dom<=0.5);refmed=dom
        cand[dn]=dict(s=s,res=res,o=o,t=t,lo=lo,hi=hi,refmed=refmed,valid=valid)
    for dn,cd in cand.items():
        if not cd["valid"]: continue
        o=cd["o"];cls[o]="outlier_"+dn;score[o]=cd["s"][o];sst[o]=U[cd["res"][o,1].astype(int)];sen[o]=U[cd["res"][o,2].astype(int)]
        sb=ok&(cd["s"]>=SUBF*cd["t"])&(cd["s"]<cd["t"]);sub|=sb
    for dn,cd in cand.items():
        n=int((cls=="outlier_"+dn).sum());nn=int(((cls=="outlier_"+dn)&null).sum())
        summ.append((j,dn,round(float(cd["t"]),2),"%d..%d"%(cd["lo"],cd["hi"]),round(cd["refmed"],2),"valid" if cd["valid"] else "excluded(direction)",n,nn))
    alle.append(pd.DataFrame(dict(idx=j,hapid=uh,seed_class=sc_,allele_class=cls,subthreshold=sub&(cls=="reference"),score=score,seg_start=sst,seg_end=sen)))
A=pd.concat(alle);A.to_csv(h2.CA+"rule283_alleles_INTERNAL.csv",index=False)
print("FDR",FDR);print("locus dir thr region ref_med direction n_outlier n_never_called_ref")
for x in summ: print(*x)
print(A.groupby(["idx","allele_class"]).size().unstack(fill_value=0).to_string());print("subthreshold",A.groupby("idx").subthreshold.sum().to_dict())
