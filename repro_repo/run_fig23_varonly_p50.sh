#!/bin/bash
# run_fig23_varonly_p50.sh: stages that build Fig 2 (variable repeats only) and Fig 3 (candidate cutoffs >= p50) from the finished scans.
# NOT included (long scan steps, run first with their own environment): 12b/12c scans (scan_sum, scan_sum_anc), the Fig 3 cutoff scan 12e_threshold_window_scan.py (F3_PCT=50) and its ancestry scan, 44d_freeze_cutoff_arm.py, 47_f3tw_chain_inputs.py.
# Usage: F23_OUT=/path/to/out/ F3_OUT=/path/to/f3tw_chain F3_UNIV=/path/to/pilot/universe_ml2_inputs bash run_fig23_varonly_p50.sh
# F23_OUT needs a trailing slash. Confirmed rule (both figures): SuSiE repeat PIP > 0.95, repeat effect given the lead SNP keeps its sign, BH q < 0.05 over the SuSiE passers, and >= 25% of the marginal beta retained (cond_rule.py; env F23_COND_Q, F23_COND_RATIO).
# All steps are deterministic (FINEMAP is no longer used; 13_finemap.py runs it only with F23_FINEMAP=1).
set -e
cd "$(dirname "$0")/fig23"
export F23_OUT MPLBACKEND=Agg OMP_NUM_THREADS=1
export F23_WORKERS=${F23_WORKERS:-8}
export F23_TMP=${F23_TMP:-$HOME/fm_tmp_repro/}; mkdir -p "$F23_TMP"
# 1. Fig 3 (exposure f3tw): combine scans, fine-map replicated candidates (eta2 floor 0)
F23_EXPO=f3tw python 12d_combine_fig2.py
F23_EXPO=f3tw F23_ETA=0.0 python 13_finemap.py
# 2. Fig 2 (exposure sum): combine all loci, then variable-only table, fine-map eta2 >= 0.05, funnel
F23_EXPO=sum python 12d_combine_fig2.py
F23_EXPO=sum python 12d_combine_fig2_varonly.py
F23_EXPO=sum python 13_finemap.py
F23_EXPO=sum python 14_funnel_varonly.py
# 3. final sets and enrichment backgrounds (cond_rule.confirm)
F3_MIN_EFFECT=0.10 F3_ABOVE_MODE=1 python 20_final_sets.py
# 4. enrichment of gain and loss loci, vs scored loci ("scored") and vs all 101,019 screened repeats ("all")
feat() { F23_FINAL="$F23_OUT$2" F23_TABLE="$F23_OUT$3" F23_FEAT="$F23_OUT$1/" F23_FG="$4" F23_BG="$F23_OUT$5" python 16_features.py; }
for d in gain loss; do
  feat feat_f3tw_scored_$d final_f3tw_$d.csv fig2_f3tw/locus_table.csv final bg_f3tw_scored.csv
  feat feat_f3tw_all_$d    final_f3tw_$d.csv fig2_f3tw/locus_table.csv final bg_all_screened.csv
  feat feat_sumvo_scored_$d final_sumvo_$d.csv fig2_sum_varonly/locus_table.csv confirmed bg_sum_varonly_scored.csv
  feat feat_sumvo_all_$d    final_sumvo_$d.csv fig2_sum_varonly/locus_table.csv confirmed bg_all_screened.csv
done
# 5. figures
python 18_compose_fig2_varonly.py
python 19_compose_supp_screened.py
( cd ../fig3 && F3_OUT="$F3_OUT" F3_UNIV="$F3_UNIV" F3_PFX=dyn python 46_compose_fig3_scan.py )
