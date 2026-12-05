import os,shutil,numpy as np,time
from concurrent.futures import ThreadPoolExecutor
P=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); R=P+'outputs/cpg_all/hap_rows2/'; L=os.path.expanduser('~/hap_rows2_local/'); os.makedirs(L,exist_ok=True)
fl=[str(f) for f in np.load(P+'outputs/cpg_all/hap_rows2_index.npz')['files']]
def one(f):
    d=L+f
    if os.path.exists(d) and os.path.getsize(d)==os.path.getsize(R+f): return 1
    shutil.copyfile(R+f,d+'.tmp'); os.replace(d+'.tmp',d); return 1
t=time.time(); n=0
with ThreadPoolExecutor(8) as ex:
    for _ in ex.map(one,fl):
        n+=1
        if n%10==0: print('copied',n,'of',len(fl),round(time.time()-t),'s',flush=True)
print('COPY DONE',flush=True)
