# GC-rich repeat methylation: Figures 1-4 reproducibility repo

Runs inside an All of Us v9 Workbench VM (long-read haplotagged BAMs and short-read CRAMs mounted or reachable). Set PYTHONHASHSEED=0 (runners do). Fonts in stages/fonts. Person-level files stay in the Workbench; counts of 20 or fewer are not exported.

## Status (updated 2026-12-25)
- Fig 1: LOCKED (2026-12-18, re-locked after the panel F spread-input fix) on the 101,019-locus universe, using ALL persons (no subsample screen). Counts (all chr): catalog 5,660,978 -> GC-rich 205,173 -> mappable, canonical motif length >= 2 -> genotypable 101,019; screened 101,015; variable 5,618; outlier 3,847; overlap 357. Autosomes: screened 98,319; variable 5,467; outlier 3,733; overlap 342. Reproduction anchor: fig1_main_outlier_repeats.png md5 bb47bde96de7bb0011d2cb1507e38851 (byte-identical on two runs; the PDF differs run to run because of embedded metadata). Run: python3 run_fig1.py (driver stages 00a, 00r, 00yr2, 00z, 02d, 02b2, 02c, 02, 03k, 03p; no path arguments, inputs in config/config_inputs.py).
- Figs 2 and 3: final rule = SuSiE repeat PIP > 0.95 AND repeat effect given the lead SNP keeps its sign AND BH q < 0.05 AND retained beta fraction >= 0.25. Fig 2 (autosomal variable repeats, exposure = summed allele length) = 622 confirmed loci (318 gain, 304 loss). Fig 3 (outlier loci, exposure = long allele, candidate cutoffs at the p50 of person-maximum lengths) = 300 (119 gain, 181 loss). chrX is excluded. A from-scratch rerun at commit 58e2f6d reproduced both sets exactly. Run: fig23/run_prep.py, then the long scans (12b, 12c, 12e) with their own environment, then run_fig23_varonly_p50.sh (usage in its header).

## Pipeline (run_all.sh VCF_DIR PERSON_LIST BED WORKDIR)
0. TRGT 5.1.0 genotyping per person on the BED (trgt_batch.py; outside this repo's stages, see DATA_MAP.md).
1. A0_parse_trgt.py: VCFs -> allele arrays (loci x persons, bp, -1 missing).
2. Fig 1: run_fig1.py (see README_FIG1.md for the panel-to-stage table).
3. Figs 2 and 3: fig23/ (stage map in fig23/README.md); Fig 3 caller and legacy scans are vendored in stages/fig3_caller.

## Known gaps
- README_FIG1.md row 6 (rules stage) still quotes counts from an earlier screen (3,522 variable, 2,735 outlier); the final Fig 1 counts are in the Status section above.
- stages/fig3_caller still reads the old 12,034-locus paired length/methylation arrays (paired2_all.pkl); the final Fig 2/3 chain does not.
- TRGT genotyping is not re-run by this repo; its output arrays are registered inputs (config/config_inputs.py, DATA_MAP.md).
- Person-level *_INTERNAL files stay in the Workbench. Mask counts < 20 in anything exported.
