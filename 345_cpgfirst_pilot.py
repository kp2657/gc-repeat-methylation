import sys
SH=int(sys.argv[1]);NSH=int(sys.argv[2])
exec(open('344_cpgfirst_scan.py').read())
lh=pd.read_csv(CA+'window_lenhash_INTERNAL.csv');rs=np.random.default_rng(11).choice(lh.idx.values,30,replace=False)
tasks=[('jadhav',j) for j in [1409,10317,10318,10319,11168,11169]]+[('rand',int(j)) for j in rs]
mine=[t for k,t in enumerate(tasks) if k%NSH==SH];rows=[]
for t,j in mine:
    t0=time.time()
    try: r=scan_locus(j,B=300);r['set']=t;r['sec']=round(time.time()-t0,1);rows.append(r);print(j,r['p'],flush=True)
    except Exception as e: print('ERR',j,repr(e),flush=True)
    pd.DataFrame(rows).to_csv(CA+'cpgfirst_pilot_s%d_INTERNAL.csv'%SH,index=False)
print('DONE',flush=True)
