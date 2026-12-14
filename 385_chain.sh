#!/bin/bash
cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
for s in 385a_fig2s_ABC 385b_fig2s_HK_features 385c_fig2s_HK_three 385d_fig2s_HK_rows 385e_fig2s_compose; do echo "== $s"; python -u $s.py || { echo FAILED $s; exit 1; }; done; echo CHAIN_DONE
