cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
python 263_fig2v7_ABC.py > r0.log 2>&1
python 269a_fig2_HK_features_v7.py > r1.log 2>&1
python 269e_fig2v6_HK_three_v7.py > r2.log 2>&1
python 269f_fig2v6_HK_rows_v7.py > r3.log 2>&1
python 265d_fig2_final_compose_v7.py > r4.log 2>&1
echo done > r_done.flag
