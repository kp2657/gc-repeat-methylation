#!/bin/bash
cd /home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
for s in 385a_fig2s_ABC 385e_fig2s_compose 386d_fig3s_HK_rows 387_fig3s_compose; do echo "== $s"; python -u $s.py || { echo FAILED $s; exit 1; }; done; echo CHAIN_DONE
