"""330: identify windows sharing one repeat: hash of person allele-length vectors (b.build_XY). No calls involved."""
import sys,hashlib,numpy as np,pandas as pd,time
src=open("312_fig3_examples.py").read();src=src[:src.index("from matplotlib.colors")];exec(src)
en2=pd.read_csv(CA+"enrich135_all_INTERNAL.csv");rows=[];t0=time.time()
for n,j in enumerate(sorted(set(en2.idx.astype(int)))):
    try:
        ix,X,Y=b.build_XY(j);o=np.argsort(ix);h=hashlib.md5(np.ascontiguousarray(np.round(np.nan_to_num(X[o],nan=-1),2)).tobytes()+np.asarray(ix)[o].tobytes()).hexdigest()
        rows.append((j,h,len(ix)))
    except Exception as e: rows.append((j,"err",0))
    if n%200==0: print(n,round(time.time()-t0),flush=True);pd.DataFrame(rows,columns=["idx","h","n"]).to_csv(CA+"window_lenhash_INTERNAL.csv",index=False)
pd.DataFrame(rows,columns=["idx","h","n"]).to_csv(CA+"window_lenhash_INTERNAL.csv",index=False);print("DONE",flush=True)
