# 277 window = CpGs covered by >=50% of calls (as Fig 3 B). (v3: indeterminate folded into reference, tagged in subthreshold) Fig 3 allele rule v2: null-calibrated LLR, cross-fit by person halves, no midpoint profile.
# per locus: profiles ref/out built from the OTHER half; LLR=ll(out)-ll(ref); t=99th pct of LLR over not-called, not-HMM-supported alleles (reference null);
# outlier if LLR>=t, reference if LLR<=0, else indeterminate. FPR for non-called reference alleles ~1% by construction.
import os,sys,importlib.util,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE);os.chdir(HERE)
import numpy as np,pandas as pd
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
A=pd.read_csv(h2.CA+os.environ.get("INF","hmm_seeded_fig3B_INTERNAL.csv"));K=pd.read_csv(h2.CA+"run141_137k_all_calls_INTERNAL.csv")
PS=pd.read_csv(h2.CA+"permscan_final_INTERNAL.csv").drop_duplicates("idx").set_index("idx");LOCI=[int(x) for x in os.environ.get("LOCI","1802,5395,4370,3083").split(",")];EPS=1e-3;PCT=float(os.environ.get("PCT","99"));rows=[];sm=[]
def ll(p,k,n):
    p=np.clip(p,EPS,1-EPS);return (k*np.log(p)+(n-k)*np.log(1-p)).sum(1)
for j in LOCI:
    a=A[A.idx==j].set_index("hapid");kk=K[K.idx==j];uh,up,nm,cov=h2.matrix(j)
    kg=kk[kk.grp==int(kk.grp.mode()[0])];cf=np.array([((kg.start.values<=u_)&(kg.end.values>=u_)).mean() for u_ in up]);inw=np.where(cf>=0.5)[0]
    if len(inw)<5:
        w5=np.convolve(cf,np.ones(5),"valid");s0=int(np.argmax(w5));inw=np.arange(s0,s0+5)
    aa,bb=inw.min(),inw.max()+1
    n=np.where(cov[:,aa:bb]>=h2.MINCOV,cov[:,aa:bb],0).astype(float);k=np.where(n>0,nm[:,aa:bb],0).astype(float)
    keep=(n>0).mean(1)>=0.3;uh2=uh[keep];n=n[keep];k=k[keep]
    m=a.reindex(uh2);seed=m.seed.values==1;hm=m.hmm.values==1;ref=~seed&~hm;ou=seed&hm
    half=(((uh2//2)*2654435761>>16)&1).astype(int);f=np.where(n>0,k/np.maximum(n,1),np.nan);llr=np.zeros(len(uh2))
    for h in (0,1):
        tr=half!=h;te=half==h
        pr=np.nan_to_num(np.nanmean(f[ref&tr],0));po=np.nan_to_num(np.nanmean(f[ou&tr],0))
        llr[te]=ll(po[None,:],k[te],n[te])-ll(pr[None,:],k[te],n[te])
    nullm=~seed&~hm;t=max(float(np.percentile(llr[nullm],PCT)),0.0)
    sub=(llr>0)&(llr<t);cn=np.where(llr>=t,"outlier","reference");seedc=np.where(seed,"called",np.where(hm,"promo","ref"))
    for s in ("ref","promo","called"):
        mk=seedc==s;sm.append((j,s,int(mk.sum()),int((cn[mk]=="reference").sum()),int((sub[mk]&(cn[mk]=="reference")).sum()),int((cn[mk]=="outlier").sum()),round(t,1)))
    rows.append(pd.DataFrame({"idx":j,"hapid":uh2,"seed_class":seedc,"rule_class":cn,"subthreshold":sub,"llr_out_vs_ref":llr,"thr":t}))
pd.concat(rows).to_csv(h2.CA+"rule7_alleles_INTERNAL.csv",index=False)
print(pd.DataFrame(sm,columns=["idx","seed_class","n","->ref","->indet","->outlier","thr"]).to_string())
