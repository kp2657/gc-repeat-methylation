# 125 (coverage-matched: haplotypes within +-15 pct of locus median CpG calls per read): methylation-first outliers. Haplotype flank methylation vs ancestry-matched locus distribution (robust z + effect floor),
# then enrichment for the Fig 1 length-outlier alleles. Unit = haplotype (hap1/hap2 of each person), as in 07.
import os,sys,glob,time,numpy as np,pandas as pd
from scipy.stats import fisher_exact
HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT,THRESH
H=os.path.expanduser("~"); T=H+"/trgt_parsed/"; A=H+"/cohort_v2/arrays/"; AR=H+"/cohort_v2/arrays_roi/"; HL=H+"/cohort_v2/arrays_hp_len/"
MINR=3; MINC=15; MINGRP=100; ZT=5.0; DT=0.20; SIGFLOOR=0.03
t0=time.time()
pers=[l.strip() for l in open(T+"persons.txt")]; spers=[l.strip() for l in open(A+"persons.txt")]; si={p:i for i,p in enumerate(spers)}; sel=np.array([si[p] for p in pers])
anc=pd.read_csv(glob.glob(os.path.expanduser("~/workspace/vwb-aou-datasets-controlled-v9/")+"v9/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv")[0],sep=chr(9))
amap=dict(zip(anc.research_id.astype(str),anc.ancestry_pred)); g=np.array([amap.get(p,"NA") for p in pers]); GROUPS=["afr","amr","eas","eur","sas"]
print("ancestry counts",{k:int((g==k).sum()) for k in GROUPS},flush=True)
ld=lambda f: np.ascontiguousarray(np.load(f,mmap_mode="r")[sel])
n1=ld(A+"n1.npy"); n2=ld(A+"n2.npy"); fm1=ld(AR+"fm1.npy"); fm2=ld(AR+"fm2.npy"); fc1=ld(AR+"fc1.npy"); fc2=ld(AR+"fc2.npy"); l1=ld(HL+"l1.npy"); l2=ld(HL+"l2.npy")
print("loaded",n1.shape,round(time.time()-t0),flush=True)
Lg=np.load(T+"long_len_loci_major.npy",mmap_mode="r"); Sh=np.load(T+"short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]; mlen=np.array([len(b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0]) for b in bed])
oc=pd.read_csv(OUT+"fig1/outlier_calls_v4.csv")
rows=[]; hrows=[]
def fe(a,b,c,d):
    if (a+b)==0 or (a+c)==0: return np.nan,np.nan
    o,p=fisher_exact([[a,b],[c,d]],alternative="greater"); return o,p
for k,j in enumerate(oc.idx.values.astype(int)):
    Lj=np.asarray(Lg[j],float); Sj=np.asarray(Sh[j],float)
    pool=np.concatenate([Lj,Sj]); pool=pool[np.isfinite(pool)&(pool>0)]
    if len(pool)<1000: continue
    p90=np.percentile(pool,90); med=np.median(pool); q1,q3=np.percentile(pool,[25,75]); sc=max(q3-q1,mlen[j])
    u=np.unique(pool[pool>med]); gap=0.0; bound=np.inf
    if len(u)>=2:
        gg=np.diff(np.concatenate([[med],u])); kk=int(np.argmax(gg)); gap=gg[kk]/sc; bound=u[kk]
    gaprule=gap>=THRESH; thr_r=THRESH*p90
    a1=l1[:,j].astype(float); a2=l2[:,j].astype(float); okl=np.isfinite(a1)&np.isfinite(a2); longA=a1>=a2
    len1=np.where(longA,Lj,Sj); len2=np.where(longA,Sj,Lj); len1[~okl]=np.nan; len2[~okl]=np.nan
    def lo(x): return (x>=thr_r)|(gaprule&(x>=bound))
    lo1=lo(len1); lo2=lo(len2)
    v1=(n1[:,j]>=MINR)&(fc1[:,j]>=MINC); v2=(n2[:,j]>=MINR)&(fc2[:,j]>=MINC)
    cp1=fc1[:,j]/np.maximum(n1[:,j],1); cp2=fc2[:,j]/np.maximum(n2[:,j],1); _c=np.concatenate([cp1[v1],cp2[v2]]); cm=np.median(_c) if len(_c)>0 else np.nan
    v1=v1&(cp1>=0.85*cm)&(cp1<=1.15*cm); v2=v2&(cp2>=0.85*cm)&(cp2<=1.15*cm)
    f1=fm1[:,j]/np.maximum(fc1[:,j],1); f2=fm2[:,j]/np.maximum(fc2[:,j],1)
    d1=np.full(len(pers),np.nan); d2=d1.copy(); z1=d1.copy(); z2=d1.copy(); ng=0
    for gi in GROUPS:
        m=(g==gi); vals=np.concatenate([f1[m&v1],f2[m&v2]])
        if len(vals)<MINGRP: v1[m]=False; v2[m]=False; continue
        ng+=1; cen=np.median(vals); sg=max(1.4826*np.median(np.abs(vals-cen)),SIGFLOOR)
        d1[m]=f1[m]-cen; d2[m]=f2[m]-cen; z1[m]=d1[m]/sg; z2[m]=d2[m]/sg
    v1&=np.isfinite(z1); v2&=np.isfinite(z2)
    d=np.concatenate([d1[v1],d2[v2]]); z=np.concatenate([z1[v1],z2[v2]]); L=np.concatenate([lo1[v1],lo2[v2]]); okL=np.concatenate([okl[v1],okl[v2]])
    keep=okL; d=d[keep]; z=z[keep]; L=L[keep]
    nv=len(d)
    if nv<MINGRP: continue
    up=(z>=ZT)&(d>=DT); dn=(z<=-ZT)&(d<=-DT); mo=up|dn
    r=dict(idx=j,n_hap=nv,n_groups=ng,n_lout=int(L.sum()),n_mup=int(up.sum()),n_mdn=int(dn.sum()),
      n_mo10=int(((np.abs(z)>=ZT)&(np.abs(d)>=0.10)).sum()),n_mo30=int(((np.abs(z)>=ZT)&(np.abs(d)>=0.30)).sum()),
      d_lout=float(np.mean(d[L])) if L.any() else np.nan,d_other=float(np.mean(d[~L])),locus_outlier=bool(oc.outlier.values[k]))
    for nm,mk in (("up",up),("dn",dn),("any",mo)):
        a=int((mk&L).sum()); b=int((mk&~L).sum()); c=int((~mk&L).sum()); dd=int((~mk&~L).sum())
        o,p=fe(a,b,c,dd); r["a_"+nm]=a; r["b_"+nm]=b; r["c_"+nm]=c; r["d_"+nm]=dd; r["or_"+nm]=o; r["p_"+nm]=p
    rows.append(r)
    for hp,(vv,dd_,zz,ll,ln,fr,od,oz) in enumerate([(v1,d1,z1,lo1,len1,f1,d2,z2),(v2,d2,z2,lo2,len2,f2,d1,z1)]):
        sel_m=vv&okl&(np.abs(zz)>=ZT)&(np.abs(dd_)>=DT)
        for pi in np.where(sel_m)[0]:
            hrows.append((j,pers[pi],hp+1,g[pi],round(float(fr[pi]),4),round(float(dd_[pi]),4),round(float(zz[pi]),2),float(ln[pi]),bool(ll[pi]),round(float(od[pi]),4) if np.isfinite(od[pi]) else np.nan))
    if k%1000==0: print(k,len(rows),len(hrows),round(time.time()-t0),flush=True)
pd.DataFrame(rows).to_csv(OUT+"cpg_all/meth_outlier_loci_covmatched_INTERNAL.csv",index=False)
pd.DataFrame(hrows,columns=["idx","person","hap","anc","frac","delta","z","len","len_outlier","other_delta"]).to_csv(OUT+"cpg_all/meth_outlier_haps_covmatched_INTERNAL.csv",index=False)
print("done",len(rows),len(hrows),round(time.time()-t0),flush=True)

import pandas as pd
from statsmodels.stats.contingency_tables import StratifiedTable
C2=OUT+'cpg_all/'
N=pd.read_csv(C2+'meth_outlier_loci_covmatched_INTERNAL.csv'); O=pd.read_csv(C2+'meth_outlier_loci_INTERNAL.csv')
for X in (N,O): X['mo']=(X.n_mup+X.n_mdn)/X.n_hap>=0.001
print('COV haps',int((N.n_mup+N.n_mdn).sum()),'ORIG haps',int((O.n_mup+O.n_mdn).sum()),'valid hap COV',int(N.n_hap.sum()),'ORIG',int(O.n_hap.sum()))
print('mo loci COV',int(N.mo.sum()),'ORIG',int(O.mo.sum()),'overlap',len(set(N.idx[N.mo])&set(O.idx[O.mo])))
for nm,X in (('COV',N),('ORIG',O)):
    ok=X[((X.a_any+X.b_any)>0)&((X.a_any+X.c_any)>0)&(X.d_any>0)]
    st=StratifiedTable([np.array([[r.a_any,r.b_any],[r.c_any,r.d_any]],float) for r in ok.itertuples()]); lo,hi=st.oddsratio_pooled_confint()
    print(nm,'MH OR any',round(st.oddsratio_pooled,2),round(lo,2),round(hi,2),'a',int(X.a_any.sum()))
print('done125',flush=True)
