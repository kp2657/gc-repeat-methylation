cd ~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
for S in 0 1 2 3; do CALLS=run141_all UNIV=fig1 OUTD=g292b SHARD=$S NSH=4 nohup python -u 292_fig3_gap_full.py >> logs/g292b_s$S.log 2>&1 & done
