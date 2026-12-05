#!/usr/bin/env python3
# 126b0: per-file locus index for hap_rows2 (rows are sorted by locus j inside each file). Saves hap_rows2_index.npz: files, starts[nf,NJ], ends[nf,NJ]
import os,time,numpy as np
from multiprocessing import Pool
D=os.path.dirname(os.path.abspath(__file__))+'/'; R=D+'outputs/cpg_all/hap_rows2/'; NJ=12100
files=sorted(f for f in os.listdir(R) if f.endswith('.npy'))
def one(f):
    a=np.load(R+f,mmap_mode='r'); j=np.ascontiguousarray(a['j'])
    q=np.arange(NJ+1); b=np.searchsorted(j,q,'left'); return b[:-1].astype(np.int64),b[1:].astype(np.int64)
if __name__=='__main__':
    t0=time.time(); out=[]
    with Pool(4) as p:
        for i,r in enumerate(p.imap(one,files)):
            out.append(r)
            if i%20==0: print('file',i,len(files),round(time.time()-t0),flush=True)
    np.savez(D+'outputs/cpg_all/hap_rows2_index.npz',files=np.array(files),starts=np.stack([o[0] for o in out]),ends=np.stack([o[1] for o in out]))
    print('done126b0',round(time.time()-t0),flush=True)
