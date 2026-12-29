# Fig 1 reproduction
Run: python3 run_fig1.py  (add --dry to print the commands). No path arguments; inputs are in config/config_inputs.py. Output goes to ~/fig1_run/, never over locked figures.

| Panel | Stage | Script (stages/) | Main input | Output |
|---|---|---|---|---|
| screen | 00a, 00r | 00a_make_screen_bed.py, 00r_fig1_screen_robust2.py | gc_rich_mappable_loci.bed, genotype arrays | screen_all_robust2.csv |
| rules | 00yr2 | 00yr2_outlier_min_support_robust_notail.py | screen_all_robust2.csv | screen_supported_robust2.csv (counts depend on the universe; locked Fig 1 on the 101,019-locus universe: 5,618 variable, 3,847 outlier, see README.md) |
| bridge | 00z | 00z_fig1_legacy_bridge.py | supported screen | variable_repeat_flags.csv, outlier_calls_v4.csv |
| G-J, L-O annotation | 02b, 02 | 02b_tss_utr_distance.py, 02_promoter_island.py | gene/CpG island annotations | locus_tss_utr_dist.csv, locus_promoter_island.csv |
| A-O figure | 03k, 03l | 03k_fig1_robust_variable.py, 03l_fig1_final_cosmetics.py | all of the above | fig1_main_outlier_repeats PNG/PDF |

See stages/VERIFICATION.md for pass/hold status. Not in the chain: 03j (superseded), run_all.sh and fig1_rules.py (old rule, on hold).

## 2026-12-18 LOCK (c): new-design Figure 1 (v8)
- Official figure = stage 03p_fig1_sketch.py (driver stage 03p; replaces 03l). Output fig1_main_outlier_repeats.png (md5 superseded: the final lock is bb47bde96de7bb0011d2cb1507e38851, see below).
- Universe: 101,019 genotyped loci (funnel: catalog 5,660,978 -> GC-rich 205,173 -> mappable + canonical motif length >= 2 -> genotypable), inputs registered in config/config_inputs.py (pilot/universe_ml2_inputs). Screened 101,015; variable 5,618; outlier 3,847; overlap 357.
- Two consecutive runs of run_fig1.py --from 03p gave byte-identical PNGs. A full run from 00a under the new config is still to be done.
- Known unregistered input: 03p reads robust_spread_per_locus_2026-12-16.csv by hard-coded path (to be moved into config).
- Superseded: previous arrow design kept as fig1_main_outlier_repeats_superseded_2026-12-18c.*

## RE-LOCK 2026-12-18 (spread-input fix)
Panel F previously read a stale spread file in the old locus numbering. Stage 02d now computes it on the 101,019-locus universe. Official PNG md5 bb47bde96de7bb0011d2cb1507e38851 (reproduced byte-identically on a second run; PDF bytes differ run to run, PNG is the anchor). Previous lock (0a00f567...) superseded.

## Stage unit tests (2026-12-26, scratch only, pushed scripts)
- 00a: screen BED rebuilt from the registered locus table, all 101,019 rows, byte-identical (md5 6638c944).
- 00r: run on a systematic subset (every 34th locus, 2,972 loci); all columns identical to the matching rows of the locked screen_all_robust2.csv except bed_idx (renumbered by the subsetting). 167 variable and 686 outlier loci, every row agrees.
- 03p onward: two consecutive runs of run_fig1.py --from 03p were byte-identical (PNG).
- Also verified in scratch (2026-12-26): 00yr2 (byte-identical, 5,618 variable / 3,847 outlier), 02b2, 02c, 02d (all byte-identical), 03k (PNG byte-identical, 1,033,428 bytes). Not separately tested: 02 (not run on its own), the full-cohort 00r run (00r checked on an every-34th-locus subset), and anything from raw reads.

## Verification addendum (2026-12-29)

- 02 (promoter/island): rerun in scratch; locus_promoter_island.csv rewritten and byte-identical to locked.
- 00r on a second subset (offset 17, every 34th locus, 2,971 loci): all columns identical to the locked screen_all_robust2.csv rows except bed_idx (renumbered in a subset).
