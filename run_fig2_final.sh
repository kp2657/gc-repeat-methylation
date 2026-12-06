#!/bin/sh
# Figure 2 final: run in order from the pipeline folder. Panels -> outputs/figs/fig2_final_draft.(png|pdf)
cd "$(dirname "$0")"
export PYTHONHASHSEED=0   # deterministic ordering of tied categories (Fig S1 motif rows differed run to run without it)
python -u 293_fig2_tables.py   # funnel tables from source outputs (writes *_rebuilt and checks identity)
python -u 263a_fig2_funnel_counts.py 2>/dev/null || ls 263a* >/dev/null   # funnel counts -> outputs/cpg_all/fig2_funnel_counts_INTERNAL.csv
python -u 263_fig2v6_ABC.py        # A funnel (230 box blue)
python -u 264_fig2v6_DE.py         # meta volcano (E in v6, B in final) + per-ancestry volcanoes (D in v6, C in final), signed slope
python -u 291_fig2_DE_from_levels.py   # D (one locus per ancestry) and E (four examples) from saved per-level tables (271a)
python -u 269a_fig2_HK_features.py # genomic-element table (230 vs other assessable)
python -u 269c_fig2_HK_motif.py    # motif table
python -u 269e_fig2v6_HK_three.py  # three-group tables (assessable / replicated / SuSiE) + plot
python -u 269f_fig2v6_HK_rows.py   # two-row F-M plot (replicated vs assessable; SuSiE vs replicated and vs assessable)
python -u 265c_fig2_final_compose.py
