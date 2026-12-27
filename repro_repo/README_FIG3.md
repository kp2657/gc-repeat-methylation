# Fig 3 chain: reproducibility notes (2026-12-26)

Driver: python repro_repo/run_fig3_scan.py --dry-run (lists every step, its environment and whether it would be skipped).

Settings that were NOT recorded before and are now fixed in the driver:
- 12e threshold/window scan: F3_PCT=50 and F3_NCUT=25 (the default F3_NCUT=15 gives different cutoffs).
- 30 haplotagged-BAM read lengths: F3_LENWIN=300. 31: F3_TRGT=1, F3_LENCOL=tract_bp_w.
- 32 allele caller: F3_MINCOV=10, F3_MINREADS=1, F3_CUT=f1cut_per_locus.csv, F3_EXCLUDE=trgt_read_flag.csv.
  The common-cloud and candidate files split rows differently from the locked copies, but 44c pools them: the pooled alleles and the resulting len_f3mx.npy are identical.

Checked against the locked outputs in scratch (one chunk or one stage at a time): 28 (loci and windows; the locked windows file stores w_start/w_end as floats, values identical), 29, 31b, 29b (all identical), 12b, 12c, 12e (new2_chr22), 13 (3 loci), 30 (2 persons), 31 (200 persons, per-person allele tables identical), 31c (all 3,689 loci, 306 flagged, identical), 12c for exposure f3tw (new2_chr22, identical), 12d for f3tw (run from the locked 12b and 12c outputs: locus table, eta2 curve and summary identical), 32 + 44c (all loci), 44d, 47.
Also checked 2026-12-26: 12e on old_chr21 and new1_chr21 (identical up to 1.8e-15), composer 46 (PNG byte-identical, also when fed the rebuilt 300-row f3tw_final_effects.csv from stage 47; the locked chain copy has 290 rows and is an older version, with the same calls on the shared loci). Not checked: the whole chain in one run (12d was tested from the locked 12c files, not a fresh 12c rerun over all chunks).
