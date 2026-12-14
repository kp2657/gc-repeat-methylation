cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/
export PYTHONHASHSEED=0
python -u v564_423c_*_auto.py || echo FAIL c
python -u v564_423d_*_auto.py || echo FAIL d
python -u v564_423f_*_auto.py || echo FAIL f
python -u v564_423e_*_auto.py || echo FAIL e
echo ALLDONE
