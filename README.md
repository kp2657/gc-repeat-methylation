# Figure 1: polymorphic GC-rich repeat outliers (All of Us long reads)

Self-contained and re-runnable. \`bash run_all.sh\` verifies the inputs against \`inputs/MANIFEST.sha256\`, then runs scripts 00-03 and writes everything to \`outputs/\`.
Re-run on 2026-11-22 from this folder: all CSV outputs and the Figure 1 PNG are byte/pixel-identical to the development copies.

## Funnel (Table S1)
TRExplorer v2.0 5,599,658 -> GC-rich 139,660 -> Screened 89,753 -> Variable 12,020 (12,017 with >=1,000 alleles analysed) -> Outlier 3,423.
- GC-rich: motif GC >= 75% (so CCG/CGG yes, CAG no); homopolymers dropped; clusters use the highest-GC motif (catalog built by pilot/build_bed.py, input build/gcrich_loci.tsv.gz).
- Screened: valid in stage-1 TRGT on 1,500 genomes (chrY removed).
- Variable (00): SD of allele length >= 1 repeat unit OR >= 0.2% of alleles are Tukey outliers (> 5 of 3,000). Reproducible rule; it supersedes the older saved list of 12,034 loci (14 of those fail the rule: all have exactly 5 outlier alleles and SD < 1).
- Outlier (01), exactly the two rules drawn in Figure 1B: longest allele >= 10x the 90th percentile, OR largest empty gap above the median >= 10x bulk spread, bulk spread = max(IQR, motif length), lengths in bp. The earlier 'locked' rare-gap rule (3,145 loci) and the 3,807 union were dropped.

## Features (02, 03)
Intersection, not distance. Promoter = RefSeq Curated NM_ transcript TSS -1,000/+100 bp, strand-aware. CpG island = UCSC cpgIslandExt. A repeat intersects if its interval overlaps by >= 1 bp.
Tests: Fisher exact, outlier vs non-outlier variable repeats; Bonferroni x3 for the stars (Table S7). Panels: E paired bars, F forest, G motif size, H ten most frequent canonical motifs (strand-collapsed).

## Scripts
| script | does | writes |
|---|---|---|
| 00_variable_set.py | Variable set from stage-1 locus stats | outputs/fig1/variable_repeat_flags.csv |
| 01_outlier_calls.py | outlier calls on 12,031 loci with >=1,000 alleles | outputs/fig1/outlier_calls_v4.csv |
| 02_promoter_island.py | promoter / island intersection for all 139,660 GC-rich loci | outputs/fig1/locus_promoter_island.csv |
| 03_fig1_main.py | Figure 1 + Tables S1, S2, S6, S6b, S7 | outputs/figs/fig1_main_outlier_repeats.{png,pdf}, outputs/tables/ |
| 04_outlier_allele_counts.py | outlier alleles per locus (5x rule) | outputs/fig1/outlier_allele_counts.csv |
| 05_methylation_eligibility.py | loci with >= k outlier alleles with methylation | outputs/fig1/outlier_methylation_eligibility.csv |
| 06_jadhav_funnel.py | funnel for the 28 Jadhav 2024 loci | outputs/fig1/jadhav_funnel.csv |
| 07-11 | paired test (heterozygotes), calibration, artifact checks, volcano/examples, threshold-test reporting | graded_*.csv, artifact_checks.csv, figs/figS_graded_* |
| 12_person_covariates.py | age, sex, ancestry per person (BigQuery, Workbench only) | person_covariates.csv (person-level, not exported) |
| 13_allele_by_ancestry.py | allele-level model within ancestry group (MINL = min distinct lengths; final run MINL=2) | allele_anc_all_l2.csv |
| 13b/17a, 14b/17b | fixed-effect meta-analysis across groups; final replicated set | allele_anc_meta_v2_l2.csv, ancestry_replicated_loci_l2.csv |
| 15, 16 | example loci by ancestry; graded vs class contrast (3-length run) | figs/figS_ancestry_example_loci.*, ancestry_replicated_class.csv |
| 18_locus_features_by_idx.py | promoter/island/motif features per locus | locus_features_by_idx.csv |
| 14g_flow_volcano_example_features.py | flow chart, per-ancestry and meta volcanoes, chr8 example, feature profile (FLOOR env var, default 0.01) | figs/figS_ancestry_flow_volcano_example.* |
helpers: config.py (paths), features_lib.py, figlib.py, palette.py (vendored from poag_progression_v4/src), fonts/ (Nimbus Sans).

Scripts 04-18 read the Workbench cohort arrays (~/cohort_v2, not in inputs/ and not checksummed); order is in run_methylation.sh (not part of run_all.sh). Superseded scripts: _archive_scripts/. Logs: logs/.

## Inputs
inputs/ holds a copy of every file the scripts read (1.2 GB; two allele-length arrays are 567 MB each). SHA-256 in inputs/MANIFEST.sha256, original locations in inputs/SOURCES.tsv. Inputs are not regenerated here (long-read TRGT genotyping and the catalog build are upstream steps).

## Known limitations
- Tables S3/S4/S5 from earlier versions were dropped (they described the superseded rules); see _archive/2026-11-22_fig1_cleanup/MOVED.tsv.
- Allele arrays come from TRGT on 1,500 PacBio genomes; no BAM re-reading.
- figlib registers fonts from fonts/ so figures render in Nimbus Sans; run scripts in a fresh process.


## Final figures: how to regenerate (updated 2026-11-25)
Final figures are in outputs/figs/final/ (README there). Order:
1. Fig 1: 03e_fig1_restore_old_top_plus_rows.py (inputs from 00-05, 12, 18; upstream catalog/variable-set tables listed in README above).
2. Fig 2: 14k_fig2_ancestry_branch.py (panels A-D; needs allele_anc_meta_cr2 tables) -> 65_eqw.py (equal-weight fits; uses 61/57, 53_stepgraded_lib.py) -> 66_make_final_classes.py (step-off/graded rule) -> 70b_fig2_strictbg.py (panels E-I, composes final).
3. Fig 3: 21_outlier_dose_perm_tiers.py (permutation test) -> 21b_signonly_hits.py (final hit rule) -> 42c_fig3_signonly.py.
4. Supplement outlier-vs-linear: 54_supp_outlier_linear.py.
Known gaps: see inputs/PROVENANCE.md (upstream tables kept; per-ancestry tables now scripted via 13c -> 49 -> 13d). Deleted 2026-11-25: superseded exploration scripts/figures (list in logs/CLEANUP_2026-11-25_deleted.txt).

## Fig 2 (357, updated 2026-12-08)
Final set = eta2>=0.10 + ancestry-replicated (692) + repeat effect given lead SNP keeps sign and |t|>=5 (300_two_way*.py, 300b_fig2_final_set.py). Panels: 263_fig2v7_ABC.py, 269a/e/f_*_v7.py, compose 265d. Run order in run_fig2_357.sh. SuSiE and the beta-retention rule are dropped. Superseded: 263_fig2v6_ABC.py, 265c, run_fig2_final.sh, run_lock*.sh/run_re357.sh/run_hk_v7*.sh (ad hoc).
