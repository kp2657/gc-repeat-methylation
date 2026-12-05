
# 171: overnight driver (2026-12-01 run). Stages run sequentially, each as 16 shards; a failed stage is recorded and skipped. Status in outputs/run_2026-12-01/status.json
import os,sys,json,time,subprocess,glob,traceback
P=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/');O=P+'outputs/';R=O+'run_2026-12-01/';os.makedirs(R+'logs',exist_ok=True)
ST=R+'status.json';status={'stages':{},'driver_start':time.strftime('%F %T')};NS=16
LOCIS=','.join(str(int(x)) for x in open(R+'loci_tested.csv').read().split()[1:])
def upd(name,**kw):
    status['stages'].setdefault(name,{}).update(kw);status['updated']=time.strftime('%F %T');json.dump(status,open(ST,'w'),indent=1)
def run_shards(name,script,env_extra,nsh=NS):
    upd(name,state='running',start=time.strftime('%F %T'))
    try:
        procs=[]
        for sh in range(nsh):
            env=dict(os.environ);env.update({k:str(v) for k,v in env_extra.items()});env.update(SHARD=str(sh),NSH=str(nsh))
            procs.append(subprocess.Popen(['python','-u',P+script],cwd=P,env=env,stdout=open(R+'logs/%s_%d.log'%(name,sh),'w'),stderr=subprocess.STDOUT))
        [p.wait() for p in procs]
        ok=sum(1 for sh in range(nsh) if 'done' in open(R+'logs/%s_%d.log'%(name,sh)).read()[-300:])
        upd(name,state='done' if ok==nsh else 'partial',shards_ok=ok,end=time.strftime('%F %T'))
    except Exception as ex:
        upd(name,state='failed',err=repr(ex)[:200],end=time.strftime('%F %T'))
def post():
    try:
        r=subprocess.run(['python','-u',P+'172_postprocess.py'],cwd=P,capture_output=True,text=True,timeout=1800)
        upd('postprocess',state='done' if r.returncode==0 else 'failed',tail=(r.stdout+r.stderr)[-400:])
    except Exception as ex: upd('postprocess',state='failed',err=repr(ex)[:200])
S3='136c_allele_level_length_enrich_nullable.py'
for k in ['all','nc56','nc79','nc10p','shlo','shhi','gain','loss']:
    run_shards('strat_'+k,S3,dict(TAG='run141_137k_'+k,OUTN='ovn_strat_'+k,BMAX=1000,LOCI=LOCIS))
post()
run_shards('region','170_region_alleles.py',dict(OUTN='ovn_reg170',TAG='run141_137k_all'))
post()
run_shards('null_pseudo',S3,dict(TAG='run141_137k_all',OUTN='ovn_null1',BMAX=1000,NULLSEED=1,LOCI=LOCIS))
run_shards('null_decoy',S3,dict(TAG='run141_137k_all',OUTN='ovn_decoy5',BMAX=1000,DECOY=5,LOCI=LOCIS))
post()
run_shards('strat_all_10k',S3,dict(TAG='run141_137k_all',OUTN='ovn_strat_all10k',BMAX=10000,LOCI=LOCIS))
post()
upd('driver',state='finished',end=time.strftime('%F %T'))
