"""Single registry of inputs. Scripts take paths from here by name, never by search. md5 filled by 00_register_inputs (to do)."""
import os
W=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/")
INPUTS={
 "gc_rich_mappable_loci_bed": dict(path=W+"pilot/gc_rich_mappable_loci.bed", rows=89841, note="genotyped loci; motif in col 5; row order = a1/a2 rows"),
 "trgt_genotype_arrays_dir": dict(path=os.path.expanduser("~/a0_full/a0"), note="a1.npy a2.npy (89841 x 12050) persons.txt; person-level, never in git; bucket copy: pipeline/inputs/a0_full_backup_2026-12-17/a0"),
 "screen_all_robust2_reference": dict(path=os.path.expanduser("~/a0_full/screen_all_robust2.csv"), note="reference output of stage 00r; reproduced exactly 2026-12-17"),
}
