import os,glob,time,subprocess,pandas as pd,numpy as np
os.chdir(os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"))
CA="outputs/cpg_all/"; NS=16
def run(outn,loci,rmax,rstop):
    open("ts_"+outn+"_loci.txt","w").write(",".join(map(str,loci)))
    for k in range(NS):
        subprocess.Popen("LOCI=$(cat ts_%s_loci.txt) T0=1.64 RMAX=%d RSTOP=%d MINC=3 OUTN=%s SHARD=%d NSH=%d nohup python -u 241c_permscan_full.py > ts_%s_s%d.log 2>&1"%(outn,rmax,rstop,outn,k,NS,outn,k),shell=True,executable="/bin/bash")
    time.sleep(30)
    while subprocess.run("pgrep -f "[2]41c_permscan_full"",shell=True,capture_output=True).stdout.strip(): time.sleep(30)
def load(outn): 
    fs=glob.glob(CA+"permscan_%s_s*_INTERNAL.csv"%outn); return pd.concat([pd.read_csv(f) for f in fs]) if fs else pd.DataFrame()
allidx=[int(x) for x in open("permscan_full_loci.txt").read().split(",")]
done=load("full16"); done_ids=set(done.idx.astype(int)) if len(done) else set()
rem=[i for i in allidx if i not in done_ids]; print("done",len(done_ids),"remaining",len(rem),flush=True)
while subprocess.run('pgrep -f "[2]41c_permscan_full"',shell=True,capture_output=True).stdout.strip(): time.sleep(30)
s1=load("ts1"); print("stage1 rows",len(s1),flush=True)
surv=sorted(s1[s1.p_perm<0.2].idx.astype(int).tolist()); print("survivors",len(surv),flush=True)
run("ts2",surv,200,10)
s2=load("ts2")
fin=pd.concat([done.assign(stage="full"),s1[~s1.idx.isin(s2.idx)].assign(stage="s1"),s2.assign(stage="s2")]).drop_duplicates("idx",keep="last")
fin.to_csv(CA+"permscan_final_INTERNAL.csv",index=False); print("FINAL",len(fin),int((fin.p_perm<0.05).sum()),flush=True)
