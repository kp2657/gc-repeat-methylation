cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
TAG=_add7062 ONLYK=756 python -u 108a4_region_means_f2.py 4 > logs/108a4_add3.log 2>&1 && python -u 108b4_susie_f2.py 1 756 > logs/108b4_add3.log 2>&1 && python -u 108c4_susie_step_f2.py 1 756 > logs/108c4_add3.log 2>&1; echo EXIT $? >> logs/108c4_add3.log
