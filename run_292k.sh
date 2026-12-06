cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
for S in 0 1 2 3; do LOCIFILE=outputs/cpg_all/fig3_compare_loci_INTERNAL.csv CALLS=run141k_all UNIV=fig1 OUTD=g292k SHARD=$S NSH=4 nohup python -u 292_fig3_gap_full.py > logs/g292k_s$S.log 2>&1 & done
