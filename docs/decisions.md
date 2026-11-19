# Decisions

## Open
- GC-rich cutoffs (GC fraction, CpG count): set in `config/project.yaml` before examining results.
- chrX: males only, or sex-stratified.
- Pre-specified phenotype classes for Stage 4 (candidates: neurodevelopmental, ocular, neurological).
- Unit of analysis for rules: locus (default) vs allele with locus random effect.
- Whether to post an early preprint on the four-locus pilot (scoop risk from Danzi/Zuchner and Sharp lab).
- Remote for this repo (GitHub private repo not yet created).

## Settled
- 2026-11-19: Paper chain is which loci methylate -> at what length -> rules -> phenotypes of methylation-defined carriers.
- 2026-11-19: Catalog is TRExplorer v2.0 (STR + VNTR); Chiu et al. (18.76M) is a sensitivity check.
- 2026-11-19: Do not assume a threshold at every locus; classify switch-like vs graded first.
- 2026-11-19: Person-level files stay in the Workbench; aggregates only, cells <20 masked.
