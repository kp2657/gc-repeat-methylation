cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/
export PYTHONHASHSEED=0
python -u v564_423a_fig2s_A_auto.py || echo FAIL a
python -u v564_423b_fig2sa_HK_features_auto.py || echo FAIL b
python -u v564_423c_fig2s_HK_three_auto.py || echo FAIL c
python -u v564_423d_fig2s_HK_rows_auto.py || echo FAIL d
python -u v564_423f_fig2s_BC_auto.py || echo FAIL f
python -u v564_423e_fig2s_compose_auto.py || echo FAIL e
echo ALLDONE
