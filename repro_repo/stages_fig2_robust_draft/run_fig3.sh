#!/bin/sh
# Figure 3 (v20 layout): panels from checkpoint tables, then compose. Upstream calling (tail scan, SuSiE 432) writes the fs417/fig3_susie tables.
cd "$(dirname "$0")"
export PYTHONHASHSEED=0
set -e
for s in ${FIG3_FROM:-413_fig3s_B_final 422_fig3r_ACD 425a_fig3t_A} 424b_fig3t_HKb 424c_fig3t_HKc 424d_fig3t_HKd 426_fig3t_compose_v20; do echo "== $s"; python -u $s.py; done
echo FIG3_DONE
