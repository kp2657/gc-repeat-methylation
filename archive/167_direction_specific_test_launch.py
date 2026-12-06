# 167: direction-specific allele-level length test on the 180 BH hits. Splits run141_137k_all calls by sign of shift, runs 136a (same statistic, same permutation null) once per direction, 8 shards each.
import os,subprocess,pandas as pd
P=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
CA=P+'outputs/cpg_all/'
c=pd.read_csv(CA+'run141_137k_all_calls_INTERNAL.csv')
c[c['shift']>0].to_csv(CA+'run141_137k_gain_calls_INTERNAL.csv',index=False)
c[c['shift']<0].to_csv(CA+'run141_137k_loss_calls_INTERNAL.csv',index=False)
en=pd.read_csv(CA+'enrich141_all_INTERNAL.csv'); hits=','.join(str(int(i)) for i in en[en.bh<0.05].idx)
for d in ('gain','loss'):
    for sh in range(8):
        env=dict(os.environ,TAG='run141_137k_'+d,OUTN='enrich141'+d,SHARD=str(sh),NSH='8',LOCI=hits)
        subprocess.Popen('cd '+P+' && python -u 136a_allele_level_length_enrich_local.py > 167_%s_%d.log 2>&1'%(d,sh),shell=True,env=env)
print('launched 16 shards; calls gain/loss rows:',int((c['shift']>0).sum()),int((c['shift']<0).sum()))
