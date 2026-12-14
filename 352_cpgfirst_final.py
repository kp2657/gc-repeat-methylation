import sys,os
SH=int(sys.argv[1]);NSH=int(sys.argv[2])
exec(open('344_cpgfirst_scan.py').read())
PEN=1.5
c=pd.read_csv(CA+'cpgfirst_candidates_INTERNAL.csv');ids=sorted(set(c.idx.astype(int))|{1409,10317,10318,10319,11168,11169})
mine=[j for k,j in enumerate(ids) if k%NSH==SH]
OUT=CA+'cpgfirst_final_s%d_INTERNAL.csv'%SH
rows=pd.read_csv(OUT).to_dict('records') if os.path.exists(OUT) else []
done={int(r['idx']) for r in rows}
for j in mine:
    if j in done: continue
    try: r=scan_locus(j,B=1000);rows.append(r);print(j,r['p'],flush=True)
    except Exception as e: rows.append(dict(idx=j,err=repr(e)[:60]));print('ERR',j,flush=True)
    pd.DataFrame(rows).to_csv(OUT,index=False)
print('DONE',flush=True)
