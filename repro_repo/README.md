# GC-rich repeat methylation: Figures 1-3 reproducibility repo

Runs inside an All of Us v9 Workbench VM (long-read haplotagged BAMs mounted). Set PYTHONHASHSEED=0 (runners do). Fonts in stages/fonts. Local git only.

## Pipeline (run_all.sh VCF_DIR PERSON_LIST BED WORKDIR)
0. TRGT 5.1.0 genotyping per person on the 89,841-locus BED (trgt_batch.py; outside this repo's stages, see docs).
1. A0_parse_trgt.py: VCFs -> allele arrays (loci x persons, bp, -1 missing).
2. 00_fig1_screen.py: single-pass Fig 1 rules (Variable: SD >= 1 unit or Tukey-outlier fraction >= 0.2%, and >= 4 distinct lengths each with >= 3 alleles; Outlier: longest >= 5x p90 or gap >= 5x bulk spread; no minimum far alleles).
3. 00z_fig1_legacy_bridge.py -> 02b_tss_utr_distance.py -> 03f_fig1_new_universe.py: Fig 1 and supplement.
4. run_fig2.sh, run_fig3.sh: Fig 2 and Fig 3 (v20) chains.

## Status (2026-12-14)
- Fig 1, old rules + old loci (00_variable_set, 01, 02, 03e, run_fig1.sh): replay-verified, pixel-identical.
- Fig 1, new loci (03f): runs end to end and renders correctly on the 1,500-person screen. Numbers from that run are a code-path test, not final. TSS/5'UTR distances (02b) agree with the legacy 1 kb flags at 99.9%, not exactly. The RepeatMasker enrichment row was dropped by decision.
- Fig 2 and Fig 3 chains: pixel-verified against the main folder, but they read the OLD locus set.
- Fig 3 caller (stages/fig3_caller): vendored unchanged; not re-pointed to new loci.

## Known gaps
- Methylation: the paired length+methylation arrays (paired2_all.pkl) exist only for the old 12,034 loci. Any variable locus outside that set needs a new BAM methylation-extraction pass. Size it after the full genotyping pass.
- taxonomy_final218_INTERNAL.csv and ndistinct_all_INTERNAL.csv are frozen from the old set and must be regenerated from the final variable set.
- Person-level *_INTERNAL files stay in the Workbench. Mask counts < 20 in anything exported.
