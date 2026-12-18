"""Single registry of inputs. Scripts take paths from here by name, never by search. md5 filled by 00_register_inputs (to do)."""
import os
W=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/")
INPUTS={
 "gc_rich_mappable_loci_bed": dict(path=W+"pilot/gc_rich_mappable_loci.bed", rows=89841, note="genotyped loci; motif in col 5; row order = a1/a2 rows"),
 "trgt_genotype_arrays_dir": dict(path=os.path.expanduser("~/a0_full/a0"), note="a1.npy a2.npy (89841 x 12050) persons.txt; person-level, never in git; bucket copy: pipeline/inputs/a0_full_backup_2026-12-17/a0"),
 "screen_all_robust2_reference": dict(path=os.path.expanduser("~/a0_full/screen_all_robust2.csv"), note="reference output of stage 00r; reproduced exactly 2026-12-17"),
}


# Fixed fingerprints, filled 2026-12-18. check_inputs() runs at the start of every driver.
CHECKS={
 "gc_rich_mappable_loci_bed":dict(md5="e87c2bbc4ed277c83acf7b87a0843d6b"),
 "screen_all_robust2_reference":dict(md5="4833baa7586adf1e90c592add9969ebe"),
 "trgt_genotype_arrays_dir":dict(files={"a1.npy":4330336328,"a2.npy":4330336328,"persons.txt":96396}),  # sizes only; md5 skipped (8 GB)
}
def check_inputs():
    import hashlib
    for k,c in CHECKS.items():
        p=INPUTS[k]["path"]
        if "md5" in c:
            got=hashlib.md5(open(p,"rb").read()).hexdigest()
            if got!=c["md5"]: raise SystemExit("INPUT CHANGED "+k+": md5 "+got)
        for f,sz in c.get("files",{}).items():
            if os.path.getsize(os.path.join(p,f))!=sz: raise SystemExit("INPUT CHANGED "+k+"/"+f)
    print("inputs verified",len(CHECKS))
