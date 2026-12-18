# Fig 1 reproduction
Run: python3 run_fig1.py  (add --dry to print the commands). No path arguments; inputs are in config/config_inputs.py. Output goes to ~/fig1_run/, never over locked figures.

| Panel | Stage | Script (stages/) | Main input | Output |
|---|---|---|---|---|
| screen | 00a, 00r | 00a_make_screen_bed.py, 00r_fig1_screen_robust2.py | gc_rich_mappable_loci.bed, genotype arrays | screen_all_robust2.csv |
| rules | 00yr2 | 00yr2_outlier_min_support_robust_notail.py | screen_all_robust2.csv | screen_supported_robust2.csv (3,522 variable, 2,735 outlier) |
| bridge | 00z | 00z_fig1_legacy_bridge.py | supported screen | variable_repeat_flags.csv, outlier_calls_v4.csv |
| G-J, L-O annotation | 02b, 02 | 02b_tss_utr_distance.py, 02_promoter_island.py | gene/CpG island annotations | locus_tss_utr_dist.csv, locus_promoter_island.csv |
| A-O figure | 03k, 03l | 03k_fig1_robust_variable.py, 03l_fig1_final_cosmetics.py | all of the above | fig1_main_outlier_repeats PNG/PDF |

See stages/VERIFICATION.md for pass/hold status. Not in the chain: 03j (superseded), run_all.sh and fig1_rules.py (old rule, on hold).
