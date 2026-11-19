# Workbench notes

Working folder in the Workbench: `~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/`
(scripts 74-77, 80p/q/r, 97-104, 103b; `results/` person-level files stay there).

## Known pitfalls
- Scanner 80p needs globals `N`, `OUTN`, `WORKERS`, `SHARD`, `NSH`.
- ONT runs need the haplotag path bypassed.
- Script 103 (circular PacBio-BAM read) is INVALID. Use 103b.
- Scanner 80p handles anchored, isolated pure-motif loci only.
- ONT replication so far: direction replicates (length vs methylation Spearman 0.711, 32 persons); length calls concordant (Spearman 0.637, 97.5% within 2 units). Bin-level dose-response and PacBio/ONT methylation concordance are not reportable (cells/overlap <20). 836 persons have both platforms.
- LINGO3 island coordinates differ from EWAS Atlas by about 16 kb (likely hg19 vs hg38, unverified).

## Rules
- Aggregates only. Cells <20 masked. Person-level files never leave the Workbench.
- Do not stop the Workbench app. Delete the notebook kernel when finished.
