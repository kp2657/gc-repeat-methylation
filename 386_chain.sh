#!/bin/bash
cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
for s in 386a_fig3s_set 386b_fig3s_HK_features 386c_fig3s_HK_three 386d_fig3s_HK_rows 387_fig3s_compose; do echo "== $s"; python -u $s.py || { echo FAILED $s; exit 1; }; done; echo CHAIN_DONE
