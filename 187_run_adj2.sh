#!/bin/bash
cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/
export TAG=run141_137k_all BMAX=0 LOCI=$(tail -n +2 outputs/run_2026-12-01/loci_tested.csv | tr -s '[:space:]' ',' | sed 's/,$//')
for sh in $(seq 0 15); do OUTN=ovn_adj2 SHARD=$sh NSH=16 python -u 186_outlier_adj2_bootstrap.py > outputs/run_2026-12-01/logs/186_$sh.log 2>&1 & done
wait; touch outputs/run_2026-12-01/logs/ovn_adj2_REALDONE
for sh in $(seq 0 15); do OUTN=ovn_adj2_null NULLSEED=1 SHARD=$sh NSH=16 python -u 186_outlier_adj2_bootstrap.py > outputs/run_2026-12-01/logs/186n_$sh.log 2>&1 & done
wait; touch outputs/run_2026-12-01/logs/ovn_adj2_ALLDONE
