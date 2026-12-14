import time
exec(open('340_flank_scan.py').read())
lh=pd.read_csv(CA+'window_lenhash_INTERNAL.csv');rs=np.random.default_rng(7).choice(lh.idx.values,20,replace=False)
tasks=[('jadhav',j) for j in [1409,10317,10318,10319,11168,11169]]+[('rand',int(j)) for j in rs]
rows=[]
for t,j in tasks:
    t0=time.time()
    try:
        r=scan_locus(j,B=500);r['set']=t;r['sec']=round(time.time()-t0,1);rows.append(r);print(r,flush=True)
    except Exception as e:
        print('ERR',j,repr(e),flush=True)
    pd.DataFrame(rows).to_csv(CA+'flank_pilot_INTERNAL.csv',index=False)
print('DONE',flush=True)
