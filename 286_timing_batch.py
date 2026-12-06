import os,sys,importlib.util,time,warnings,numpy as np,pandas as pd
warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE);os.chdir(HERE)
sp=importlib.util.spec_from_file_location("h2",HERE+"267_hmm2_calibrate.py");h2=importlib.util.module_from_spec(sp);sp.loader.exec_module(h2)
R7=pd.read_csv(h2.CA+"rule7_alleles_INTERNAL.csv");K=pd.read_csv(h2.CA+"run141_137k_all_calls_INTERNAL.csv",usecols=["idx"])
print("rule7 loci:",R7.idx.nunique(),"seed-call loci:",K.idx.nunique(),flush=True)
loc=K.idx.value_counts().index[:200:10].tolist()
ok=0;fail=0;t0=time.time()
for j in loc:
    t=time.time()
    try:
        uh,up,nm,cov=h2.matrix(j);ok+=1;print(j,uh.shape,len(up),round(time.time()-t,1),"s",flush=True)
    except Exception as e:
        fail+=1;print(j,"FAIL",str(e)[:80],flush=True)
print("ok",ok,"fail",fail,"total s",round(time.time()-t0,1),flush=True)
