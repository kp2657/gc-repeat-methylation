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

Drivers: run_fig2.py (expo sum), run_fig3.py (expo long, gain only, outlier loci); common code in run_fig23_common.py. run_prep.py runs 10, 11, 12a.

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
