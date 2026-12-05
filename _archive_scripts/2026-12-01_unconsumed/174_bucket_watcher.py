
import os,json,time,subprocess
P=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/');R=P+'outputs/run_2026-12-01/'
def st(): 
    try: return json.load(open(R+'status.json'))['stages']
    except Exception: return {}
done=set()
while True:
    s=st();ready=s.get('region',{}).get('state') in ('done','partial') and s.get('strat_all',{}).get('state') in ('done','partial')
    fin=s.get('driver',{}).get('state')=='finished'
    key=('r' if ready else '')+('f' if fin else '')
    if ready and key not in done:
        r=subprocess.run(['python','-u',P+'173_classify_buckets.py'],cwd=P,capture_output=True,text=True);open(R+'buckets_run_%s.log'%(key or 'x'),'w').write(r.stdout+r.stderr);done.add(key)
    if fin and 'f' in ''.join(done): break
    time.sleep(60)
