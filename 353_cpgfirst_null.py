import sys,os,glob
SH=int(sys.argv[1]);NSH=int(sys.argv[2])
exec(open('344_cpgfirst_scan.py').read())
PEN=1.5
S=pd.concat([pd.read_csv(f) for f in glob.glob(CA+'cpgfirst_outl_*_INTERNAL.csv')]);S=S[S.err.isna()] if 'err' in S else S
ids=sorted(set(S.idx.astype(int)));np.random.default_rng(9).shuffle(ids)
mine=[int(j) for k,j in enumerate(ids) if k%NSH==SH]
OUT=CA+'cpgfirst_null_s%d_INTERNAL.csv'%SH
rows=pd.read_csv(OUT).to_dict('records') if os.path.exists(OUT) else []
done={int(r['idx']) for r in rows}
for n,j in enumerate(mine):
    if j in done: continue
    try:
        rng=np.random.default_rng(1000+j);up,Lp,A,G,Ll=prep(j);Rg=rankmat(G);Rl=rankmat(Ll)
        ug=np.unique(A);grp=[np.where(A==a)[0] for a in ug];r=dict(idx=j)
        for s in range(3):
            Lq=Lp.copy()
            for gi in grp: Lq[gi]=Lp[rng.permutation(gi)]
            r['g%d'%s]=round(stat(Lq,Rg,up,rng,KGRID)[0],2);r['l%d'%s]=round(stat(Lq,Rl,up,rng,KGRID)[0],2)
        rows.append(r)
    except Exception as e: rows.append(dict(idx=j,err=repr(e)[:50]))
    if n%10==0: pd.DataFrame(rows).to_csv(OUT,index=False);print(n,len(mine),flush=True)
pd.DataFrame(rows).to_csv(OUT,index=False);print('DONE',flush=True)
