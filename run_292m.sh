cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
# PRIMARY Fig 3 run (2026-12-06): reference-filtered calls (no mode filter), Fig 1 universe, alleles need >=50% of region CpGs observed (MINOBS)
for S in 0 1 2 3; do CALLS=run141k_all UNIV=fig1 MINOBS=0.5 OUTD=g292m SHARD=$S NSH=4 nohup python -u 292_fig3_gap_full.py > logs/g292m_s$S.log 2>&1 & done
