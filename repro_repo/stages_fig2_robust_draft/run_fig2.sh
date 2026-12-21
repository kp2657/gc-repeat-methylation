#!/bin/sh
# Figure 2: tables from checkpoints (436,433,434,435,437), then figure from tables (423a-f). Every count is read from a table.
cd "$(dirname "$0")"
export PYTHONHASHSEED=0
set -e
python -u 436_fig2_detect_rule.py
python -u 433_fig2_relaxed_replication.py
python -u 434_fig2_susie_final.py
python -u 435_fig2_funnel_counts.py
python -u 437_fig2_v564_inputs.py
python -u 394_fig2s_DE_two_loci.py
cp outputs/figs/fig2s_D.png outputs/figs/fig2t_D.png
cp outputs/figs/fig2s_E.png outputs/figs/fig2t_E.png
for s in 423a_fig2s_A_auto 423b_fig2sa_HK_features_auto 423c_fig2s_HK_three_auto 423d_fig2s_HK_rows_auto 423f_fig2s_BC_auto 423e_fig2s_compose_auto; do python -u $s.py; done
echo FIG2_DONE
