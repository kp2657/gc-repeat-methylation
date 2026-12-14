cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/
export PYTHONHASHSEED=0
python -u v564_423a_fig2s_A_auto.py 2>&1 | tail -2
python -u v564_423e_fig2s_compose_auto.py 2>&1 | tail -2
echo ALLDONE
