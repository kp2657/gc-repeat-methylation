# DATA_MAP: where everything lives (one index for reproducibility and audit)
Root: workspace bucket, 20261117_AFF3_lrwgs_census/   (written 2026-12-15; update when anything is added)
Rule: nothing already used by a locked figure is moved; new data for the 1,651 new loci lives ONLY under pilot/new_methyl/.

## A. Genotypes and locus calls
- TRGT 5.1.0 full-cohort genotypes, 89,841 loci x 12,050 persons: parsed arrays on the 16-core app (~/a0_full/a0/a1.npy, a2.npy; copy status: see repro_repo/README). Locus calls: ~/a0_full/locus_calls_final_INTERNAL.csv (screened 89,750; variable 9,395; outlier 2,735; both 743).
- Old locus set (12,034): pipeline/inputs/trgt_v2/adv12034.trgt.bed

## B. Methylation, OLD loci (12,034)
- Scan rows (per person): pilot/results/full_v2/ (rows.tar, persons_scanned_manifest.tsv)
- Old regions: pilot/roi_final.roi.tsv / .meta.tsv
- Per-CpG raw (11,788 persons, +-1 kb): pipeline/outputs/cpg_all/raw/
- Fetch/pack code: pipeline/archive/99_cpg_all_variable_fetch.py, 100_cpg_all_pack.py

## C. Methylation, NEW loci (1,651 autosomal: 444 variable, 1,215 outlier)  -- all under pilot/new_methyl/
- new1651.trgt.bed, new1651.scan.bed, roi_new.roi.tsv/.meta.tsv  (locus and region definitions; flanks 1 kb only)
- full_shard0|1|2/{rows,rows_roi,timing}  (scan output, 12,081 persons, 0 errors; scanner = pilot/scripts/11_scan_v2.py, validated identical to old rows on 3 persons)
- arrays/  (n/l/m/c 0-2 per-haplotag arrays 12,081 x 1,651; long/short allele length in units; new1651_bed_idx.npy)
- cpg_raw/  (per-CpG raw, 11,788 persons, +-1 kb; loci_new.csv; fetch_log.tsv)
- Code: pilot/scripts/20n_build_new_loci_arrays.py, 99n_cpg_new_loci_fetch.py, 100n_cpg_new_pack.py, copy_new_methyl_shard.py (also in pipeline/repro_repo/stages/)
- Local-only, rebuildable: ~/cpg_packed_new on app A (packed form of cpg_raw)

## D. Figures
- LOCKED: Fig 1 pipeline/outputs/figs/fig1_main_outlier_repeats.png; Fig 2 (357) backups in outputs/figs/backup_locked_357_2026-12-13/. Do not overwrite.
- Repro repo (local git): pipeline/repro_repo/ ; run order and README there.

## E. Decisions and logs
- Project docs: claude/overnight-2026-12-15-array-build-log.md (decisions: same Fig 2 rules for new loci, flanks only, no promoters/islands), claude/wiring-status-and-pass-2026-12-14.md (stale)


## New-loci Fig 2/3 wiring (2026-12-15)
- Code: stages/new_loci/ (126n array/CpG extract, new_shim.py, 241n permscan, 226n eta, 266n replication, 108n SuSiE, fig3n/ scan 407n and relaxed rerun 417n with patched 404n/406n/404rn/406rn).
- Locked Fig 1 flags (89,841 loci; 2,735 outlier, 9,395 variable on the OLD 89,841-locus set; superseded by the locked Fig 1 on the 101,019-locus universe: 5,618 variable, 3,847 outlier, see README.md): stages/outputs/new_loci/screen_supported_LOCKED_fig1_flags.csv (source ~/a0_full/screen_supported.csv). Matched to the 1,651 new loci by chrom+start: fig1_outlier_flags_new1651_INTERNAL.csv (1,215 outliers). The reconstructed-flag version was discarded (renamed SUPERSEDED in workspace, not in repo).
- Fig 3 on new loci (locked outliers only): fs407n scan 931 tested; relaxed rerun fs417n 193 of 284 tested; pooled 1,124 tested, 73 at P<=0.05, 0 at BH q<0.05 (4 loci at the 2e-4 permutation floor miss at pooled n). SuSiE not run (no calls).
- Fig 2 on new loci: 17 after eta; SuSiE passes 2 (idx 160, 1295). Not yet merged into the Fig 2 funnel or draft.
- Person-level files (region_means, hap_rows) are NOT in the repo; they stay under pilot/new_methyl/ in the workspace.

## Fig 2 (564) and Fig 3 (43) locked rebuild, 2026-12-16
Scripts in stages/: lv_423a_fig2_A, lv_423c/d/f/e (Fig 2 panels + compose), lv_424b/c/d, lv_425a, lv_422, lv_413, lv_426 (Fig 3 panels + compose v20). Inputs are person-level INTERNAL tables kept outside the repo.
