#!/bin/bash
cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/
export MCOV=3 NSH=16 QTH=0.2 STAT=wp
for i in $(seq 0 15); do SHARD=$i OUTN=mix170h python -u 170h_region_mixed_cfg.py > /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/run_2026-12-01/logs/mix170h_$i.log 2>&1 & done
wait
echo real > /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/run_2026-12-01/logs/mix170h_REALDONE
for i in $(seq 0 15); do SHARD=$i OUTN=mix170h_null NULLSEED=1 python -u 170h_region_mixed_cfg.py > /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/run_2026-12-01/logs/mix170h_null_$i.log 2>&1 & done
wait
echo done > /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/run_2026-12-01/logs/mix170h_ALLDONE
