#!/bin/sh
# Figure 1: raw inputs (stage-1 TRGT statistics and long-read TRGT parse in config.IN) -> outputs/figs/fig1_main_outlier_repeats.(png|pdf), figS1_fig1_quadrant_subsets
cd "$(dirname "$0")"
export PYTHONHASHSEED=0   # deterministic ordering of tied categories (Fig S1 motif rows differed run to run without it)
python -u 00_variable_set.py        # variable repeats (SD >= 1 unit or >5 Tukey outliers per 3,000; >= MINLEN distinct lengths) -> fig1/variable_repeat_flags.csv (11,261)
python -u 01_outlier_calls.py       # outlier repeats -> fig1/outlier_calls_v4.csv
python -u 02_promoter_island.py     # promoter / CpG island annotation -> fig1/locus_promoter_island.csv
python -u 03e_fig1_restore_old_top_plus_rows.py   # all Fig 1 panels + supplementary tables S6/S7 + Fig S1
