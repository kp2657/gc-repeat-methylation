import time,sys,os
SH=int(sys.argv[1]);NSH=int(sys.argv[2])
exec(open('340_flank_scan.py').read())
KFRAC=0.01
lh=pd.read_csv(CA+'window_lenhash_INTERNAL.csv');ids=np.array(sorted(lh.idx.unique()));np.random.default_rng(5).shuffle(ids)
mine=[int(j) for k,j in enumerate(ids) if k%NSH==SH]
OUT=CA+'flank_all_s%d_INTERNAL.csv'%SH
done=set(pd.read_csv(OUT).idx.astype(int)) if os.path.exists(OUT) else set()
rows=pd.read_csv(OUT).to_dict('records') if os.path.exists(OUT) else []
for n,j in enumerate(mine):
    if j in done: continue
    t0=time.time()
    try:
        r=scan_locus(j,B=100)
        if r['p']<=0.1: r=scan_locus(j,B=1000);r['ext']=1
        else: r['ext']=0
        r['sec']=round(time.time()-t0,1);rows.append(r)
    except Exception as e:
        rows.append(dict(idx=j,err=repr(e)[:60]))
    if n%5==0: pd.DataFrame(rows).to_csv(OUT,index=False);print(n,len(mine),flush=True)
pd.DataFrame(rows).to_csv(OUT,index=False);print('DONE',flush=True)
