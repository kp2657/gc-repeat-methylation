cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
# add replicated loci missing from Fig 2 SuSiE (targets appended), then fine-map only the new k
python -u 108a4_region_means_f2.py > logs/108a4_add.log 2>&1 && python -u 108b4_susie_f2.py 1 756 > logs/108b4_add.log 2>&1 && python -u 108c4_susie_step_f2.py 1 756 > logs/108c4_add.log 2>&1; echo EXIT $? >> logs/108c4_add.log
