import sys,os
SH=int(sys.argv[1]);NSH=int(sys.argv[2])
exec(open('344_cpgfirst_scan.py').read())
PEN=1.5
import glob
c=pd.read_csv(CA+'cpgfirst_called_thr4_INTERNAL.csv');have=set()
for f in glob.glob(CA+'cpgfirst_final_s*_INTERNAL.csv'): have|=set(pd.read_csv(f).idx.astype(int))
ids=sorted(set(c.idx.astype(int))-have|{6314,7814,9150})
mine=[j for k,j in enumerate(ids) if k%NSH==SH]
OUT=CA+'cpgfirst_final2_s%d_INTERNAL.csv'%SH
rows=pd.read_csv(OUT).to_dict('records') if os.path.exists(OUT) else []
done={int(r['idx']) for r in rows}
for j in mine:
    if j in done: continue
    try: r=scan_locus(j,B=1000);rows.append(r);print(j,r['p'],flush=True)
    except Exception as e: rows.append(dict(idx=j,err=repr(e)[:60]));print('ERR',j,flush=True)
    pd.DataFrame(rows).to_csv(OUT,index=False)
print('DONE',flush=True)
