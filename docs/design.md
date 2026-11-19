# Experimental design

Question: which polymorphic GC-rich repeats methylate, at what length, and what are the rules?
Phenotype associations follow, restricted to loci that methylate and have rules.

## Stage 0: Locus set
- Start from TRExplorer v2.0 (5,599,658 loci, STR + VNTR). Dedupe the v2.1 pre-release extended boundaries.
- Annotate: GC fraction, CpG count, promoter/island overlap, isolated repeat vs variation cluster.
- Define "GC-rich" by explicit cutoffs in `config/project.yaml`, frozen before any results are examined.
- Add a matched non-GC-rich comparator set to show the rules are specific to GC-rich repeats.
- chrX: analyse males first or sex-stratified (X-inactivation confounds methylation in females).
- Two tracks: isolated repeats (copy number vs methylation) and clusters (haplotype sequence, span, CpG count, methylation over span). Cluster membership is a covariate.

## Stage 1: Per-allele measurement
- PacBio is the discovery platform. ONT replicates in persons with both platforms.
- Per allele: length (units, longest pure run, total span), interruptions, methylation over repeat-internal CpGs, flank windows, and the overlapping island/promoter.
- Alleles assigned from spanning reads. Minimum spanning-read and CpG-coverage filters. Report the fraction of methylated reads as well as the mean.

## Stage 2: Per-locus length-methylation model
- Unit is the allele, with person as a random effect; ancestry and cis haplotype as covariates.
- Models: flat, graded, switch (sigmoid or change-point). Compare by cross-validated likelihood.
- Report class, onset length, slope, maximum methylation. Require a minimum number of alleles on each side of the transition; list loci that fail.
- ONT: direction and length calls only until bin-level PacBio/ONT concordance is resolved.

## Stage 3: Rules
- Unit is the locus. Outcomes: class, onset length, maximum methylation.
- Pre-specified predictors: purity, CpG density, island/promoter overlap, flank baseline methylation, cluster membership, PLVI.
- Penalized model, leave-one-locus-out validation.
- External anchors: FMR1 (~200), BCLAF3 (117-172), AFF3, DIP2B and FAM193B discrepancies.

## Stage 4: Phenotypes
- Exposure: methylation-defined carrier (allele above locus threshold).
- Only loci with enough carriers. Pre-specified phenotype classes. Multiple-testing control.
- Optional: SNP-tag proxies for loci with a high-AUC tag, with separate validation.

## Gates
1. Pilot: build the estimator on LINGO3, then run it unchanged on AFF3, FAM193B and TCF4.
2. Scanner: the current scanner handles isolated pure-motif loci only. Clusters need a second track.
3. Locus count: if fewer than about 10 loci have estimable transitions, fall back to a deep four-locus story.
