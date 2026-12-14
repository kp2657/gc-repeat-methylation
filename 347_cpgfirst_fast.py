import sys
exec(open('344_cpgfirst_scan.py').read())
def fast(j,B=20):
    rng=np.random.default_rng(j);up,Lp,A,G,Ll=prep(j);Rg=rankmat(G);Rl=rankmat(Ll);out=dict(idx=j,npers=len(Lp))
    ug=np.unique(A);grp=[np.where(A==a)[0] for a in ug]
    for nm,R in (('gain',Rg),('loss',Rl)):
        for pen in (1.0,1.5):
            global PEN;PEN=pen
            o=stat(Lp,R,up,rng,KGRID);nul=[]
            for bb in range(B if pen==1.0 else 0):
                Lq=Lp.copy()
                for gi in grp: Lq[gi]=Lp[rng.permutation(gi)]
                nul.append(stat(Lq,R,up,rng,KGRID)[0])
            tag=nm+str(pen)
            out[tag+'_s']=round(o[0],1);out[tag+'_k']=o[1]
            out[tag+'_reg']=('%d..%d(%d)'%(up[o[2][0]],up[o[2][1]],o[2][1]-o[2][0]+1)) if o[2] else '-'
            if nul: out[nm+'_nullmax']=round(max(nul),1);out[nm+'_nullmed']=round(float(np.median(nul)),1)
    PEN=1.0;return out
lh=pd.read_csv(CA+'window_lenhash_INTERNAL.csv');rs=np.random.default_rng(11).choice(lh.idx.values,30,replace=False)
tasks=[('jadhav',j) for j in [1409,10317,10318,10319,11168,11169]]+[('rand',int(j)) for j in rs]
rows=[]
for t,j in tasks:
    try: r=fast(j);r['set']=t;rows.append(r)
    except Exception as e: print('ERR',j,repr(e),flush=True)
    pd.DataFrame(rows).to_csv(CA+'cpgfirst_fast_INTERNAL.csv',index=False)
print('DONE',flush=True)
