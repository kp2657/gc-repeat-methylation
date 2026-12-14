cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
# PRIMARY Fig 3 run (Kenneth 2026-12-06 07:15): reference-filtered calls (run141k_all: 135b per-call reference filter, NO mode filter), Fig 1 universe.
# Waits for the 401-locus comparison run (same OUTD) to finish; resumable, so those loci are skipped.
while pgrep -f "OUTD=g292k" >/dev/null || pgrep -f "292_fig3_gap_full.py" >/dev/null; do sleep 60; done
for S in 0 1 2 3; do CALLS=run141k_all UNIV=fig1 OUTD=g292k SHARD=$S NSH=4 nohup python -u 292_fig3_gap_full.py >> logs/g292k_full_s$S.log 2>&1 & done
