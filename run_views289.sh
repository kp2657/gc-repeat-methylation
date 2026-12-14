cd ~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
for L in 1802 4370 5395 3083; do LOCUS=$L RULE=rule289_for_view_INTERNAL.csv python -u 276b_fig3_locus_alleles_modal.py > logs/v289_$L.log 2>&1; done
