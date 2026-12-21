#!/usr/bin/env python3
"""99n: per-CpG methylation for the 1,651 NEW loci (+-1 kb) from the AoU v9 per-haplotype pb-CpG-tools beds; same method as archive/99_cpg_all_variable_fetch.py (tabix on remote hap beds).
Usage: python 99n_cpg_new_loci_fetch.py WORKERS [LIMIT]  (resumable). Persons = the 11,788 persons of the old outputs/cpg_all/raw. Out: ~/cpg_new/raw/<p>.tsv.gz (hap, chrom, start, end, mod, typ, cov, nmod, nun, disc)."""
import os, sys, subprocess, time, gzip, threading, concurrent.futures as cf
R=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/")
O=os.path.expanduser("~/cpg_new/"); os.makedirs(O+"raw",exist_ok=True)
PJ=os.environ["GOOGLE_CLOUD_PROJECT"]; W=1000
BASE="gs://vwb-aou-datasets-controlled/v9/wgs/long_read/methylation/"
NW=int(sys.argv[1]); LIM=int(sys.argv[2]) if len(sys.argv)>2 else None
bed=[l.rstrip().split("\t") for l in open(R+"pilot/new_methyl/new1651.trgt.bed")]
regs=["%s:%d-%d"%(b[0],max(1,int(b[1])-W),int(b[2])+W) for b in bed]
open(O+"loci_new.csv","w").write("idx,chrom,s,e\n"+"".join("%d,%s,%s,%s\n"%(i,b[0],b[1],b[2]) for i,b in enumerate(bed)))
pers=sorted(int(f.split(".")[0]) for f in os.listdir(R+"pipeline/outputs/cpg_all/raw"))
if LIM: pers=pers[:LIM]
tok={"t":"","ts":0}; lock=threading.Lock()
def env(force=False):
    with lock:
        if force or time.time()-tok["ts"]>900 or not tok["t"]:
            for _ in range(4):
                t=subprocess.run("gcloud auth print-access-token",shell=True,capture_output=True,text=True).stdout.strip()
                if t: tok["t"]=t; tok["ts"]=time.time(); break
                time.sleep(3)
        return dict(os.environ,GCS_OAUTH_TOKEN=tok["t"],GCS_REQUESTER_PAYS_PROJECT=PJ)
def fetch(p):
    out=O+"raw/%d.tsv.gz"%p
    if os.path.exists(out): return p,0,0,"skip"
    t0=time.time(); n=0; lines=[]
    for hap in (1,2):
        u="%s%d/%d.hap%d.bed.gz"%(BASE,p,p,hap)
        for att in range(4):
            r=subprocess.run(["tabix",u]+regs,capture_output=True,text=True,env=env(force=att>0),timeout=900)
            if not (r.returncode!=0 and not r.stdout): break
            time.sleep(5*(att+1))
        if r.returncode!=0 and not r.stdout: return p,0,time.time()-t0,"ERR "+r.stderr[:200].replace(chr(10)," ")
        for l in r.stdout.split(chr(10)):
            if l: lines.append("%d\t%s\n"%(hap,l)); n+=1
    with gzip.open(out+".tmp","wt") as f: f.writelines(lines)
    os.rename(out+".tmp",out)
    return p,n,time.time()-t0,"ok"
t0=time.time()
with cf.ThreadPoolExecutor(NW) as ex, open(O+"fetch_log.tsv","a") as lg:
    for p,n,s,st in ex.map(fetch,pers):
        lg.write("%d\t%d\t%.1f\t%s\n"%(p,n,s,st)); lg.flush()
print("done",len(pers),"persons",round(time.time()-t0,1),"s")
