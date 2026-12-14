cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
# Fig 3 run MINCALLS=3 with DUMP of per-allele region means (calibration input), all else as g292m. DUMPD is on LOCAL disk.
export PYTHONHASHSEED=0
for S in 0 1 2 3; do DUMPD=/home/jupyter/fig3_dump_n3 MINCALLS=3 CALLS=run141k_all UNIV=fig1 MINOBS=0.5 OUTD=g292n3 SHARD=$S NSH=4 nohup python -u 292_fig3_gap_full.py > logs/g292n3_s$S.log 2>&1 & done
