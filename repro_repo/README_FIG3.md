# Fig 3 chain: reproducibility notes (2026-12-26)

Driver: python repro_repo/run_fig3_scan.py --dry-run (lists every step, its environment and whether it would be skipped).

Settings that were NOT recorded before and are now fixed in the driver:
- 12e threshold/window scan: F3_PCT=50 and F3_NCUT=25 (the default F3_NCUT=15 gives different cutoffs).
- 30 haplotagged-BAM read lengths: F3_LENWIN=300. 31: F3_TRGT=1, F3_LENCOL=tract_bp_w.
- 32 allele caller: F3_MINCOV=10, F3_MINREADS=1, F3_CUT=f1cut_per_locus.csv, F3_EXCLUDE=trgt_read_flag.csv.
  The common-cloud and candidate files split rows differently from the locked copies, but 44c pools them: the pooled alleles and the resulting len_f3mx.npy are identical.

Checked against the locked outputs in scratch (one chunk or one stage at a time): 28 (loci and windows; the locked windows file stores w_start/w_end as floats, values identical), 29, 31b, 29b (all identical), 12b, 12c, 12e (new2_chr22), 13 (3 loci), 30 (2 persons), 31 (200 persons, per-person allele tables identical), 31c (all 3,689 loci, 306 flagged, identical), 12c for exposure f3tw (new2_chr22, identical), 12d for f3tw (run from the locked 12b and 12c outputs: locus table, eta2 curve and summary identical), 32 + 44c (all loci), 44d, 47.
Also checked 2026-12-26: 12e on old_chr21 and new1_chr21 (identical up to 1.8e-15), composer 46 (PNG byte-identical, also when fed the rebuilt 300-row f3tw_final_effects.csv from stage 47; the locked chain copy has 290 rows and is an older version, with the same calls on the shared loci). Not checked: the whole chain in one run (12d was tested from the locked 12c files, not a fresh 12c rerun over all chunks).


## Fig 3 selection rule (2026-12-30)
- Exposure cutoff scan (12e): candidate cutoffs come from person-max allele lengths at or above the 50th percentile (F3_PCT=50, F3_NCUT=25); at least 20 persons at or above the cutoff (F3_MINA=20); no cap on the share of alleles beyond it (F3_MAXFRAC=1.0, the default).
- Final set (20_final_sets, F23_PART=f3): SuSiE repeat PIP > 0.95 and the conditioning rule, as before, then (a) F3_MIN_EFFECT=0.10: the mean window methylation of exposed minus unexposed persons must be at least 0.10 in absolute value and agree with the call; (b) F3_ABOVE_MODE=1: the cutoff must lie above the modal person-max allele length of the locus, so the exposed group cannot be the typical allele.
- Result with these settings: 125 loci (36 gain, 89 loss). Loci whose cutoff fell at the common allele length, or whose call disagreed with the observed difference, are no longer called.
- Site allele-group plots (site_data/export_allele_bins.py) list the loci with allele-level data whose binned difference is at least 0.10 in the direction of the call.
