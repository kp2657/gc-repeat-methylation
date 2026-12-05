#!/bin/sh
# Figure 2 final: run in order from the pipeline folder. Panels -> outputs/figs/fig2_final_draft.(png|pdf)
cd "$(dirname "$0")"
python -u 263a_fig2_funnel_counts.py 2>/dev/null || ls 263a* >/dev/null   # funnel counts -> outputs/cpg_all/fig2_funnel_counts_INTERNAL.csv
python -u 263_fig2v6_ABC.py        # A funnel (230 box blue)
python -u 264_fig2v6_DE.py         # meta volcano (E in v6, B in final) + per-ancestry volcanoes (D in v6, C in final), signed slope
python -u 237_fig2v5_FG.py && python -u 240_fig2v5_G2.py   # per-ancestry level panels and fitted-curve examples (final D, E)
python -u 269a_fig2_HK_features.py # genomic-element table (230 vs other assessable)
python -u 269c_fig2_HK_motif.py    # motif table
python -u 269e_fig2v6_HK_three.py  # three-group tables (assessable / replicated / SuSiE) + plot
python -u 269f_fig2v6_HK_rows.py   # two-row F-M plot (replicated vs assessable; SuSiE vs replicated and vs assessable)
python -u 265c_fig2_final_compose.py
