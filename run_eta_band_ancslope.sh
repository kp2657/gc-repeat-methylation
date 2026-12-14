cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
# eta2 sensitivity (2026-12-06): ancestry slopes for detected loci with 0.05<=eta2<0.10, same settings as ancslope4
export PYTHONHASHSEED=0
L=$(cat outputs/cpg_all/eta_band05_loci_INTERNAL.txt)
for k in 0 1 2 3; do LOCI=$L OUTPFX=ancslope4b SHARD=$k NSH=4 nohup python -u 266_ancslope_unrelated.py > logs/266b_s$k.log 2>&1 & done
wait; echo ALLDONE >> logs/266b_s0.log
