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


# Added 2026-12-18: the Fig 1 chain's supported screen table (output of stage 00yr2, byte-equal to driver run). Figs 2 and 3 take their locus universe from it.
INPUTS["fig1_screen_supported"]=dict(path=W+"pilot/fig1_screen_supported_robust2_2026-12-18.csv",rows=89841,note="stage 00yr2 output; 3,522 variable (3,423 autosomal), 2,735 outlier; supersedes screen_all_robust2 for universe definitions")
CHECKS["fig1_screen_supported"]=dict(md5="e72b4466dc37a0dd8af0d097a9b3016f")

# Added 2026-12-18: 101,019-locus universe (ml2 funnel, canonical motif length >= 2, genotypable loci) merged old+new TRGT genotypes; built by stages 00g and 00i.
INPUTS["universe_arrays_dir"]=dict(path=W+"pilot/universe_ml2_inputs", rows=101019, note="a1.npy a2.npy (124672 x 12050, bp, -1 missing; symlinks to pilot/merged_universe), persons.txt, loci.tsv; person-level, never in git")
INPUTS["universe_locus_bed"]=dict(path=W+"pilot/universe_ml2_inputs/gc_rich_mappable_loci.bed", rows=101019, note="11-col locus table for the universe, row order = a1/a2 rows (00i); cols 1-5 read by 00a")
CHECKS["universe_locus_bed"]=dict(md5="1d8718e342a812d6ee67276a01bf4141")
CHECKS["universe_arrays_dir"]=dict(files={"a1.npy":4869115928,"a2.npy":4869115928,"persons.txt":96396})

# TRExplorer catalog (starting point of the locus funnel). Verified by md5 inside 00_locus_funnel.py (2.6 GB; too slow to hash on every driver start).
INPUTS["trexplorer_catalog"]=dict(path=W+"pilot/catalog/TR_catalog.5660978_loci.20261206_102430.tsv.gz", md5="c775ad34ab418a8a6e70c61cf51b1b33", size=2645034270, note="TRExplorer catalog, 5,660,978 loci, file stamp 20261206_102430; downloaded 2026-12-18 (see pilot/catalog/download.log)")

INPUTS["refseq_curated"]=dict(path=W+"pipeline/inputs/ncbiRefSeqCurated.txt.gz",md5="b079f98248c868e745f9cce1c48b703c",size=4801131,note="UCSC RefSeq curated; copied 2026-11-22 from ~/clust (inputs/SOURCES.tsv)")
INPUTS["cpg_islands"]=dict(path=W+"pipeline/inputs/cpgIslandExt.txt.gz",md5="17da03fd8be6e33d2c09228df677a0f8",size=717984,note="UCSC cpgIslandExt; copied 2026-11-22 from ~/clust (inputs/SOURCES.tsv)")

# Fig 2 / Fig 3 inputs (registered 2026-12-21)
INPUTS["universe_locus_table"]=dict(path=W+"pilot/universe_ml2_inputs/locus_table_ml2.tsv", md5="7807bbe6d6f5ef48e6ac67cfcfaac43c", note="101,019-locus numbering (new_index = bed_idx), ReferenceMotif/CanonicalMotif; motif length gives repeat units in Fig 3 panels")
INPUTS["ancestry_preds"]=dict(path=os.path.expanduser("~/fig23_run/ancestry_preds.tsv"), md5="32f65dc22a91581985b2ecfc23b5a2f3", size=220856406, note="copy of All of Us v9 ancestry_preds.tsv (see fig23/run_prep.py)")
INPUTS["packed_cpg_dirs"]=dict(path=os.path.expanduser("~/cpg_packed*"), note="per-person packed pb-CpG-tools haplotype CpG arrays (person.npy + person.off.npy); sets old=11788, new1=11788, new2=11788 persons; person-level, never in git")
INPUTS["haplotagged_bams"]=dict(path=os.path.expanduser("~/workspace/vwb-aou-datasets-controlled-v9/v9/wgs/long_read/haplotagged_bams/"), note="All of Us v9 PacBio haplotagged BAMs (gcsfuse mount), read by fig3/30_hap_reads.py; HP tag gives haplotype")
CHECKS["universe_locus_table"]=dict(md5="7807bbe6d6f5ef48e6ac67cfcfaac43c")
CHECKS["ancestry_preds"]=dict(md5="32f65dc22a91581985b2ecfc23b5a2f3")
