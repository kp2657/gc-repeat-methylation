import os,glob,time,subprocess,pandas as pd
os.chdir(os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"))
CA="outputs/cpg_all/"; NS=16
def load(o):
    fs=glob.glob(CA+"permscan_%s_s*_INTERNAL.csv"%o); return pd.concat([pd.read_csv(f) for f in fs]) if fs else pd.DataFrame()
allidx=[int(x) for x in open("permscan_full_loci.txt").read().split(",")]
done=pd.concat([load("full16"),load("full17")]); ids=set(done.idx.astype(int)); rem=[i for i in allidx if i not in ids]; print("done",len(ids),"remaining",len(rem),flush=True)
open("rs_loci.txt","w").write(",".join(map(str,rem)))
for k in range(NS):
    subprocess.Popen("LOCI=$(cat rs_loci.txt) T0=1.64 RMAX=200 RSTOP=10 MINC=3 OUTN=full18 SHARD=%d NSH=%d nohup python -u 241c_permscan_full.py > rs_s%d.log 2>&1"%(k,NS,k),shell=True,executable="/bin/bash")
time.sleep(60)
while subprocess.run('pgrep -f "[2]41c_permscan_full"',shell=True,capture_output=True).stdout.strip(): time.sleep(30)
fin=pd.concat([done,load("full18")]).drop_duplicates("idx",keep="last")
fin.to_csv(CA+"permscan_final_INTERNAL.csv",index=False); print("FINAL",len(fin),int((fin.p_perm<0.05).sum()),flush=True)
