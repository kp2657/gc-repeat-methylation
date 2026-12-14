cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
# Fig 3 run with MINOBS=0.3 (Kenneth 2026-12-06), restricted to loci with a candidate region in g292m (regions do not depend on MINOBS)
export PYTHONHASHSEED=0
for S in 0 1 2 3; do LOCIFILE=outputs/cpg_all/g292m3_loci_INTERNAL.csv CALLS=run141k_all UNIV=fig1 MINOBS=0.3 OUTD=g292m3 SHARD=$S NSH=4 nohup python -u 292_fig3_gap_full.py > logs/g292m3_s$S.log 2>&1 & done
