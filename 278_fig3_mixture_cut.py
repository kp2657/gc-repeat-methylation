# 278 Fig 3 allele class: per-locus 2-component mixture on region mean (call window, as Fig 3 B) AND the likelihood rule (277/rule7).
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
    x=rm[ok].reshape(-1,1);g=GaussianMixture(2,random_state=0,n_init=3).fit(x);mu=g.means_.ravel();sd=np.sqrt(g.covariances_.ravel());w=g.weights_
    dom=int(np.argmax(w));mn=1-dom;sep=abs(mu[0]-mu[1])/np.sqrt((sd[0]**2+sd[1]**2)/2);want_low=mu[dom]>0.5;side_ok=(mu[mn]<mu[dom]) if want_low else (mu[mn]>mu[dom])
    post=np.full(len(rm),np.nan);post[ok]=g.predict_proba(x)[:,mn]
    mixout=(post>=0.5)&side_ok&(sep>=2);l7=(r.rule_class.values=="outlier")
    cls=np.where(ok&mixout&l7,"outlier",np.where(ok,"reference","NA"));sub=ok&(l7&~mixout)
    out.append(pd.DataFrame({"idx":j,"hapid":uh[ok],"rule_class":cls[ok],"subthreshold":sub[ok],"rm":rm[ok],"post_minor":post[ok],"seed_class":r.seed_class.values[ok]}))
    sm.append((j,int(ok.sum()),round(mu[dom],2),round(mu[mn],2),round(w[mn],3),round(sep,1),bool(side_ok),int((ok&l7).sum()),int((cls=="outlier").sum())))
pd.concat(out).to_csv(h2.CA+"rule8_alleles_INTERNAL.csv",index=False)
print(pd.DataFrame(sm,columns=["idx","n","dom_mean","minor_mean","minor_w","sep_sd","side_ok","rule7_outliers","rule8_outliers"]).to_string())
