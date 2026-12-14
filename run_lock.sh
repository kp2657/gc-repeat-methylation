cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
python 263_fig2v7_ABC.py > lk0.log 2>&1
python 269f_fig2v6_HK_rows_v7.py > lk1.log 2>&1
python 265d_fig2_final_compose_v7.py > lk2.log 2>&1
echo done > lk_done.flag
