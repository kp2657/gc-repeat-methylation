# Figures 1-3: how to rebuild (pipeline folder)

All scripts run from this folder. Drivers set PYTHONHASHSEED=0 (deterministic ordering). Person/haplotype-level files (*_INTERNAL*) never leave the Workbench.

## Upstream raw inputs (config.IN; produced by the earlier long-read census pipeline)
str_dist_raw_all.csv, final_outlier_calls.csv, trgt_s1_parsed/{loci.tsv, locus_stats_units_v2.npz}, build/gcrich_loci.tsv.gz,
trgt_parsed/{long,short}_len_loci_major.npy, trgt_v2/adv12034.trgt.bed, per-CpG methylation arrays (inputs/old_disk/cohort_v2/arrays*, ~/hap_rows2_local).

## Figure 1 - run_fig1.sh (~3 min)
| step | script | output |
|---|---|---|
| variable repeats (11,261 by rule; 11,258 analysed) | 00_variable_set.py | outputs/fig1/variable_repeat_flags.csv |
| outlier repeats (4,105) | 01_outlier_calls.py | outputs/fig1/outlier_calls_v4.csv |
| promoter / CpG island annotation | 02_promoter_island.py | outputs/fig1/locus_promoter_island.csv |
| all panels, Fig S1, Tables S6/S7 | 03e_fig1_restore_old_top_plus_rows.py | outputs/figs/fig1_main_outlier_repeats.(png/pdf), figS1_fig1_quadrant_subsets |
Verified 2026-12-06: tables and main PNG byte-identical on rerun.

## Figure 2 - run_fig2_final.sh (panels + tables, ~5 min) after the expensive upstream steps
Upstream (hours; rerun only if inputs change): 241c_permscan_full.py (sharded) + 243/244 driver -> permscan_final_INTERNAL.csv (window per locus);
226f_eta_perm.py -> run_2026-12-01/eta226f_s*; 266_ancslope_unrelated.py -> ancslope4_s* (per-ancestry slopes; n_k = alleles, np_k = persons);
108a4_region_means_f2.py -> 108b4_susie_f2.py (linear) -> 108c4_susie_step_f2.py (step codings); 271a_fig2_anc_levels.py (FIGLOCI=...) -> lvl_unc/, lvl_anc/.
Universe tables taxonomy_final218_INTERNAL.csv, ndistinct_all_INTERNAL.csv (run_2026-12-01): writer not yet identified (see overnight log).
| panel | script | data |
|---|---|---|
| funnel tables (4,494 / 912 / 730-692 / 230) | 293_fig2_tables.py | fig2_funnel_detected, fig2_funnel_etaset, fig2_rep4, fig2_final_set (*_rebuilt identical) |
| A funnel | 263a_fig2_funnel_counts.py, 263_fig2v6_ABC.py | fig2_funnel_counts_INTERNAL.csv |
| B meta volcano, C per-ancestry volcanoes (|z|) | 264_fig2v6_DE.py | fig2_rep4 |
| D one locus per ancestry, E four examples | 291_fig2_DE_from_levels.py | lvl_anc/, lvl_unc/ |
| F-M genomic element and motif enrichment | 269a, 269c, 269e, 269f | fig2_HK_*_INTERNAL.csv |
| compose | 265c_fig2_final_compose.py | outputs/figs/fig2_final_draft.(png/pdf) |

## Figure 3 - window-based gap rule (in progress; design: project doc fig3-window-gap-rule-2026-12-05)
Calls: run141_all_calls_INTERNAL.csv (extended depth-aware run calls, 141a; unfiltered).
| step | script |
|---|---|
| gap rule per locus (sharded, resumable) | 292_fig3_gap_full.py via run_292b.sh / run_292c.sh (CALLS=run141_all UNIV=fig1 OUTD=g292b) |
| audit counts | 294_fig3_audit.py (OUTD=...) |
| audit views | 295_fig3_audit_views.py |
| single-locus views | 276b_fig3_locus_alleles_modal.py |
Downstream (enrichment + BH, ancestry checks, SuSiE + conditional test): pending.
