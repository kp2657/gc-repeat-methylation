import sys,os
SH=int(sys.argv[1]);NSH=int(sys.argv[2])
exec(open('344_cpgfirst_scan.py').read())
PEN=1.5
def fast(j,B=20):
    rng=np.random.default_rng(j);up,Lp,A,G,Ll=prep(j);Rg=rankmat(G);Rl=rankmat(Ll);out=dict(idx=j,npers=len(Lp))
    ug=np.unique(A);grp=[np.where(A==a)[0] for a in ug]
    for nm,R in (('gain',Rg),('loss',Rl)):
        o=stat(Lp,R,up,rng,KGRID)
        out[nm+'_s']=round(o[0],2);out[nm+'_k']=o[1]
        if o[2]: out[nm+'_rs']=int(up[o[2][0]]);out[nm+'_re']=int(up[o[2][1]]);out[nm+'_rn']=o[2][1]-o[2][0]+1
        if o[0]>=10:
            nul=[]
            for bb in range(B):
                Lq=Lp.copy()
                for gi in grp: Lq[gi]=Lp[rng.permutation(gi)]
                nul.append(stat(Lq,R,up,rng,KGRID)[0])
            out[nm+'_nmax']=round(max(nul),2);out[nm+'_nmed']=round(float(np.median(nul)),2)
    return out
lh=pd.read_csv(CA+'window_lenhash_INTERNAL.csv');oo=pd.read_csv('outputs/fig1/outlier_allele_counts.csv');ids=np.array(sorted(set(lh.idx.astype(int))&set(oo.idx.astype(int))));np.random.default_rng(5).shuffle(ids)
ids=ids[::-1]
mine=[int(j) for k,j in enumerate(ids) if k%NSH==SH]
import glob
def alldone():
    s=set()
    for f in glob.glob(CA+'cpgfirst_outl_*_INTERNAL.csv'):
        try: s|=set(pd.read_csv(f).idx.astype(int))
        except Exception: pass
    return s
OUT=CA+'cpgfirst_outl_x%d_INTERNAL.csv'%SH
rows=pd.read_csv(OUT).to_dict('records') if os.path.exists(OUT) else []
done={int(r['idx']) for r in rows}
for n,j in enumerate(mine):
    if n%10==0: done=done|alldone()
    if j in done: continue
    try: rows.append(fast(j))
    except Exception as e: rows.append(dict(idx=j,err=repr(e)[:60]))
    if n%10==0: pd.DataFrame(rows).to_csv(OUT,index=False);print(n,len(mine),flush=True)
pd.DataFrame(rows).to_csv(OUT,index=False);print('DONE',flush=True)
