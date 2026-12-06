# 288 dip test on region mean (modal call window) of ALL assessed alleles, per locus
import os,sys,importlib.util,warnings
warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE);os.chdir(HERE)
import numpy as np,pandas as pd
from diptest import diptest
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
K=pd.read_csv(h2.CA+"run141_137k_all_calls_INTERNAL.csv")
LOCI=[int(x) for x in os.environ.get("LOCI","1802,5395,4370,3083").split(",")]
for j in LOCI:
    uh,up,nm,cov=h2.matrix(j);f=np.where(cov>=h2.MINCOV,nm/np.maximum(cov,1),np.nan)
    kk=K[K.idx==j];kg=kk[kk.grp==int(kk.grp.mode()[0])]
    cf=np.array([((kg.start.values<=u)&(kg.end.values>=u)).mean() for u in up]);inw=np.where(cf>=0.5)[0]
    if len(inw)<5:
        w5=np.convolve(cf,np.ones(5),"valid");s0=int(np.argmax(w5));inw=np.arange(s0,s0+5)
    rm=np.nanmean(f[:,inw],1);rm=rm[~np.isnan(rm)]
    d,p=diptest(np.sort(rm))
    print(j,"n",len(rm),"dip",round(d,4),"p",round(p,4),"hist10",np.histogram(rm,bins=10,range=(0,1))[0].tolist(),flush=True)
