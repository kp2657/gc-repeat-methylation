cd ~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
# wait for the provisional run (run_292.sh) to finish, then run on unfiltered extended calls, Fig 1 universe
while pgrep -f "292_fig3_gap_full.py" >/dev/null; do sleep 60; done
for S in 0 1 2 3; do CALLS=run141_all UNIV=fig1 OUTD=g292b SHARD=$S NSH=4 nohup python -u 292_fig3_gap_full.py > logs/g292b_s$S.log 2>&1 & done
