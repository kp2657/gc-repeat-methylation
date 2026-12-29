# fig23: Figures 2 and 3 (GC-rich repeat methylation, All of Us v9 long reads)

Universe: 8,858 autosomal loci = Fig 1 variable U outlier (genotyped 101,019-locus numbering).
Fig 2 = all autosomal variable loci, exposure = sum of allele lengths (repeat units, TRGT a1/a2), gain and loss.
Fig 3 ~ locked outlier loci, exposure ~ long-allele length (candidate cutoffs at the p50 of person-maximum lengths), gain and loss.

## Stage map
| stage | script | output (out/) |
|---|---|---|
| 10 | 10_locus_packed_map.py | locus_packed_map.csv |
| 11 | 11_persons_lengths.py | persons_analysis.csv, len_long/short/sum.npy |
| 11b | 11b_pcs.py | pcs.npy (16 PCs) |
| 12a | 12a_methylation_matrices.py | meth/<set>_<chr>.npz |
| 12b | 12b_methylation_scan.py | scan_<expo>/ (shared window rule, adaptive permutations) |
| 12c | 12c_ancestry_slopes.py | scan_<expo>_anc/ |
| 12d | 12d_combine_fig2.py | fig2_<expo>/ (discovery, IV-meta replication, eta2 curve) |
| 13 | 13_finemap.py, 13_susie.R | finemap_<expo>/ (susieR + FINEMAP) |
| 14 | 14_funnel.py | fig_<expo>_final/ funnel + final loci |
| 15 | 15_figure.py | fig_<expo>_panels.png/pdf |

Driver: run_fig23_varonly_p50.sh (final chain); common code in run_fig23_common.py.

## Rules (interview decisions 2026-12-18)
- Flank CpGs only; window = contiguous run of >=3 CpGs (gaps >200 bp break), max sum(score)/sqrt(width).
- Covariates: ancestry strata (permute within), 16 PCs, age, sex. No per-person coverage floor.
- Permutations adaptive to 10,000 (stop at 10 exceedances), p=(exceed+1)/(nperm+1); discovery BH q<0.05.
- Replication: IV-meta BH q<0.05 and same sign in every testable ancestry (n>=6), >=1 testable.
- Fine-mapping +-250 kb, MAF >= 1%, SuSiE L=5. Confirmed (final rule, 2026-12-24) = SuSiE repeat PIP > 0.95 AND repeat effect given the lead SNP keeps its sign AND BH q < 0.05 AND retained beta fraction >= 0.25 (cond_rule.py, default F23_COND_RATIO 0.25). FINEMAP is no longer used for confirmation. Fig 2 = 622 loci (318 gain, 304 loss); Fig 3 = 300 (119 gain, 181 loss); chrX excluded.
- eta2 cutoff 0.05 (see run_fig23_varonly_p50.sh).

## Checks
- Negative controls (exposure of a shifted locus): calibrated (far shift: 1.0% at p<0.01).
- Determinism: identical rerun of new2_chr22 matches in every column (2026-12-20).
- Person-level files stay internal; exports mask counts <20.

## Environment
Workers set OMP/OPENBLAS/MKL threads=1. Env vars: F23_OUT, F23_EXPO, F23_MAXPERM, F23_WORKERS, F23_ONLY, F23_SHIFT, F23_OUTLIER_ONLY, F23_ETA, F23_GAIN_ONLY.

## Stage unit tests (2026-12-26, scratch only, pushed scripts, compared with the locked outputs)
- 10: locus_packed_map.csv identical (8,858 loci). 11: persons_analysis.csv and len_long/short/sum.npy identical. 11b: pcs.npy identical.
- 12a: one chunk (new2_chr22, 121 loci x 204 CpGs x 11,757 persons) identical. 12b (new2_chr22) and 12c (exposures sum and f3tw) identical. 12d (f3tw, from the locked 12b/12c files) identical.
- 12d_varonly and 14_funnel_varonly (exposure sum, from the locked 12b/12c/13 files): locus table, eta2 curve, summary, funnel and final loci identical (622 confirmed: 318 gain, 304 loss).
- 18_compose_fig2_varonly: PNG byte-identical; PDF differs only in the embedded /CreationDate (7 bytes).
- 13: SuSiE on 3 loci identical. 12e (new2_chr22, F3_NCUT=25, F3_PCT=50; the default NCUT=15 does not reproduce).
- Verified later the same day: stage 16 (8 runs, all 16 outputs identical), stage 20 (all 8 outputs identical), 12a on a second chunk (new1_chr21), 12b and 12c on old_chr21 and new1_chr21 (identical), 12e on old_chr21 and new1_chr21 (new1 identical; old differs at floating-point noise, max 1.8e-15), Fig 3 composer 46 (PNG byte-identical; PDF differs only by the creation date). Not unit-tested: 15_figure (not in the final chain) and the whole chain in one run. README_FIG3.md lists the Fig 3 stage checks.
- Settings that matter for Fig 3: F3_PCT=50, F3_NCUT=25 (12e), F3_MINA as set in run_fig3_scan.py.

## Verification, fresh run of 12b/12c/12e over all 66 chunks (2026-12-29)

Scratch run of the pushed scripts (no locked file written), compared with the locked outputs:

- 12b (sum), 12c (sum), 12c (f3tw): all 66 chunk tables identical to locked.
- 12e (f3tw, F3_PCT=50, F3_NCUT=25): 66 chunks, all columns identical except stat; 62 of 66 chunk files differ in stat only (max 1.6e-3; 2 of 3,733 rows differ by more than 1e-9). diff and n_hi identical.
- 12d from the fresh files: Fig 2 (sum and varonly) locus_table, eta2_curve, summary.json identical; Fig 3 (f3tw) eta2_curve and summary.json identical, locus_table differs in stat only (max 1.6e-3).
- 13 (SuSiE, sum, F23_LIMIT=43): 43 loci, all fields identical to locked except secs (run time).
- 12a one large chunk each: new1_chr20, new2_chr18 and old_chr18 arrays (bed_idx, pos, intract, M, persons) identical to locked (old_chr18 is IO-bound; F23_WORKERS=1 was used).

### 12e stat difference explained (2026-12-29)

The only fresh-vs-locked difference in 12e (stat, max 1.6e-3 in 2 of 3,733 rows) is the BLAS thread count. Rerunning chunk new2_chr16 with OMP_NUM_THREADS=1 reproduces the fresh run exactly (max diff 0) and differs from the locked file by 1.6e-3; the same run with default threads reproduces the locked file exactly (max diff 0). Window, cutoff, p, exceed, eta2 are unaffected. Summation order only; set OMP_NUM_THREADS to match if bit-for-bit stat is wanted (locked run: default threads).
