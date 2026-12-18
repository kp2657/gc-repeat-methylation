# Verification table (Fig 1 chain), 2026-12-17/18

Each stage was rerun from scripts in a scratch folder (outputs written outside the repo) and compared with the existing output.

| Stage | Script | What it does | Test | Result |
|---|---|---|---|---|
| 10 | stages/10_map_variable_loci_to_scan_numbering.py | maps 3,522 variable loci to the 12,034 scan numbering | rerun | PASS (3,522 / 3,423 autosomal / 3,173 exact / 250 not in scan set) |
| 11 | stages/11_verify_genome_count.py | counts persons in the genotype arrays | rerun | PASS (12,050 unique; arrays 89,841 x 12,050) |
| 00a | stages/00a_make_screen_bed.py | builds the motif BED for the screen from gc_rich_mappable_loci.bed | byte-identical to scratch BED; row order confirmed by 00r reproduction | PASS |
| 00r | stages/00r_fig1_screen_robust2.py | screen with robust variable rule (no tail branch) | all 12 columns equal to a0_full/screen_all_robust2.csv (variable 3,524; outlier raw 19,027) | PASS |
| 00yr2 | stages/00yr2_outlier_min_support_robust_notail.py | outlier support filter + variable_core | all 18 columns equal to screen_supported_robust2.csv (variable 3,522; outlier 2,735) | PASS |
| 00z | stages/00z_fig1_legacy_bridge.py | bridge tables for the figure | both tables equal to fig1_new_sup_robust2 (89,750 loci) | PASS (the printed 'mismatch 16292' = 19,027 raw minus 2,735 supported; expected) |
| 02b | stages/02b_tss_utr_distance.py | TSS and 5' UTR distance per GC-rich locus | 139,660 rows, 5 columns equal to existing | PASS |
| 02 | stages/02_promoter_island.py | promoter and CpG island flags | rerun; compared with existing file (all columns equal); island 31,821, promoter 17,295, both 13,545 | PASS (identical to existing locus_promoter_island.csv, 139,660 x 5) |
| 03k | stages/03k_fig1_robust_variable.py | Fig 1 figure and tables | numbers match draft (89,750 screened; 3,522 variable; 2,735 outlier; matched 3,522 of 3,522); fonts: embedded Nimbus Sans only | PASS (GC-rich funnel box now 139,660, computed) |
| 03l | stages/03l_fig1_final_cosmetics.py | final cosmetics | same numbers; Venn 3,369 / 153 / 2,582 | PASS |
| 03j | stages/03j_robust_spread_count.py | spread table | not used by 03k; hard-coded paths; reads an older screen file | SUPERSEDED (do not run) |
| run_all.sh | run_all.sh | old chain | runs old rule (fig1_rules.py), does not reproduce final Fig 1 | HOLD (stale) |
| fig1_rules.py | stages/fig1_rules.py | OLD variable rule | superseded by fig1_rules_robust2.py | HOLD (stale) |

Font note: 03k and 03l now import stages/fontguard.py, which registers stages/fonts/NimbusSans-*.otf. matplotlib logs one 'weight bold' warning on the first lookup, but the bold request resolves to NimbusSans-Bold.otf; the PDF embeds Nimbus Sans Regular, Bold and Italic only.

Font check: fontguard.check_pdf_fonts on the rerun PDF found only NimbusSans-Regular, Bold, Italic.

## Full driver run (run_fig1.py, no path arguments), 2026-12-18
All eight stages (00a, 00r, 00yr2, 00z, 02b, 02, 03k, 03l) ran from the repo scripts and registry inputs. Screen, supported screen and both bridge tables are equal to the reference files; counts 89,841 loci / 89,750 screened / 3,522 variable / 2,735 outlier / 139,660 GC-rich. Embedded fonts: Nimbus Sans only. Two consecutive runs from 03k give byte-identical PNGs (md5 7ad0b320...), equal to the earlier verified rerun.
Fix found by this run: tied motifs in the bottom motif panels were ordered by set iteration (varies between Python processes); 03k and 03l now tie-break by motif name.
