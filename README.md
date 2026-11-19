# gc-repeat-methylation

Which polymorphic GC-rich tandem repeats methylate, at what length, and what predicts it?
Phased, single-molecule methylation in All of Us long-read genomes, then phenotype tests on
methylation-defined carriers.

## Data policy (read first)

- This repo holds **code, config, docs and aggregate outputs only**.
- Person-level files (reads, per-person tables, per-allele tables with person IDs) stay in the
  Verily Workbench. They must never be committed.
- Aggregate outputs are shared only with small cells (<20) masked. Use `gcrep.masking`.
- `tools/check_no_person_data.py` runs as a pre-commit hook. Enable it once per clone:
  `git config core.hooksPath .githooks`

## Layout

| Path | Contents |
| --- | --- |
| `docs/design.md` | Experimental design, stages and gates |
| `docs/prior_art.md` | Prior work and how this study differs |
| `docs/decisions.md` | Open and settled decisions, with dates |
| `docs/workbench_notes.md` | Workbench environment notes and known pitfalls |
| `config/project.yaml` | Catalog version, cohort, thresholds (unset values must be frozen before analysis) |
| `config/loci_pilot.tsv` | Pilot loci (coordinates to fill from the catalog) |
| `src/gcrep/` | Tested utilities: manifest, masking, GC-rich filter |
| `scripts/` | Stage scripts. Import the Workbench scripts here, one stage at a time |
| `tools/` | Repo guards |
| `workbench/` | How to run this repo inside the Workbench |

## Stages

0. Locus set: export the catalog, annotate, freeze the GC-rich definition.
1. Per-allele length, purity and methylation (repeat-internal, flank, island/promoter).
2. Per-locus length-methylation model: flat vs graded vs switch.
3. Rules: locus-level features that predict class, onset length and maximum methylation.
4. Phenotypes: methylation-defined carriers, pre-specified phenotype classes.

Each stage writes a run manifest (`gcrep.manifest`) with the commit hash, parameters and input checksums.

## Quick start

```
python -m pip install -e . pytest pyyaml pandas
make test
make check
```
