#!/bin/bash
cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/
export MCOV=3 NSH=16
for i in $(seq 0 15); do SHARD=$i OUTN=mix170g python -u 170g_region_mixed_observed.py > /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/run_2026-12-01/logs/mix170g_$i.log 2>&1 & done
wait
for i in $(seq 0 15); do SHARD=$i OUTN=mix170g_null NULLSEED=1 python -u 170g_region_mixed_observed.py > /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/run_2026-12-01/logs/mix170g_null_$i.log 2>&1 & done
wait
echo done > /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/run_2026-12-01/logs/mix170g_ALLDONE
