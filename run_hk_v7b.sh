cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
python 269e_fig2v6_HK_three_v7.py > hk_1.log 2>&1
python 269f_fig2v6_HK_rows_v7.py > hk_2.log 2>&1
python 265d_fig2_final_compose_v7.py > hk_3.log 2>&1
echo done > hk_done.flag
