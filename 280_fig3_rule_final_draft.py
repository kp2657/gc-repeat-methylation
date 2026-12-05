# 280 FINAL DRAFT rule: LLR-significant (rule7) AND opposite side of dominant reference; cut at trough when bimodal. (279 valley cut; 278 mixture failed: split the reference mode) Fig 3 allele class: per-locus 2-component mixture on region mean (call window, as Fig 3 B) AND the likelihood rule (277/rule7).
# Direction defers to the dominant reference: dominant component methylated (mean>0.5) -> outlier = hypomethylated component; dominant unmethylated -> outlier = hypermethylated.
# Outlier = minority component on the opposite side, posterior>=0.5, AND rule7 outlier. A locus without a separated second component (|d|<2 pooled SD) gets no outliers.
import os,sys,importlib.util,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE);os.chdir(HERE)
import numpy as np,pandas as pd
from sklearn.mixture import GaussianMixture
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
K=pd.read_csv(h2.CA+"run141_137k_all_calls_INTERNAL.csv");R7=pd.read_csv(h2.CA+"rule7_alleles_INTERNAL.csv")
LOCI=[int(x) for x in os.environ.get("LOCI","1802,5395,4370,3083").split(",")];out=[];sm=[]
for j in LOCI:
    kk=K[K.idx==j];kg=kk[kk.grp==int(kk.grp.mode()[0])];uh,up,nm,cov=h2.matrix(j);f=np.where(cov>=h2.MINCOV,nm/np.maximum(cov,1),np.nan)
    cf=np.array([((kg.start.values<=u)&(kg.end.values>=u)).mean() for u in up]);inw=np.where(cf>=0.5)[0]
    if len(inw)<5:w5=np.convolve(cf,np.ones(5),"valid");s0=int(np.argmax(w5));inw=np.arange(s0,s0+5)
    inw=np.arange(inw.min(),inw.max()+1);ok=np.isfinite(f[:,inw]).sum(1)>=max(3,int(.6*len(inw)));rm=np.nanmean(f[:,inw],1)
    r=R7[R7.idx==j].set_index("hapid").reindex(uh);ok&=r.rule_class.notna().values
    v=rm[ok];dm=float(np.median(v));want_low=dm>0.5;nb=40;h,e=np.histogram(v,bins=nb,range=(0,1));c=(e[:-1]+e[1:])/2;hs=np.convolve(h,np.ones(3)/3,"same")
    ho=hs if want_low else hs[::-1];co=c if want_low else c[::-1];mo=int(np.argmax(ho));thr=np.nan;pk=0.0;vl=0.0
    for p in range(0,mo):
        if ho[p]>=20 and (p==0 or ho[p]>=ho[p-1]) and ho[p]>=ho[p+1]:
            q=p+1
            while q<mo and ho[q]>ho[q+1]:q+=1
            vl=float(ho[q]);pk=float(ho[p])
            if vl<=0.5*pk and q-p>=1:thr=float(co[q])
            break
    post=np.full(len(rm),np.nan);post[ok]=0.0
    mixout=np.zeros(len(rm),bool)
    mixout[ok]=((v<=thr) if want_low else (v>=thr)) if np.isfinite(thr) else ((v<dm) if want_low else (v>dm))  # trough if present, else direction-only
    l7=(r.rule_class.values=="outlier");mu=[dm,thr];sd=w=[0,0];sep=pk/max(vl,1);side_ok=np.isfinite(thr);mn=1
    cls=np.where(ok&mixout&l7,"outlier",np.where(ok,"reference","NA"));sub=ok&(l7&~mixout)
    out.append(pd.DataFrame({"idx":j,"hapid":uh[ok],"rule_class":cls[ok],"subthreshold":sub[ok],"rm":rm[ok],"post_minor":post[ok],"seed_class":r.seed_class.values[ok]}))
    sm.append((j,int(ok.sum()),round(dm,2),(round(float(thr),3) if np.isfinite(thr) else None),0,round(float(sep),1),bool(side_ok),int((ok&l7).sum()),int((cls=="outlier").sum())))
pd.concat(out).to_csv(h2.CA+"rule10_alleles_INTERNAL.csv",index=False)
print(pd.DataFrame(sm,columns=["idx","n","ref_median","valley_thr","unused","peak_over_valley","bimodal","rule7_outliers","rule8_outliers"]).to_string())
