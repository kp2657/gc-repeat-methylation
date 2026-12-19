"""00_locus_funnel.py -- ONE script: TRExplorer catalog -> GC-rich -> mappable -> genotypable -> (already genotyped | still to genotype).
Every rule is a named constant below and is printed in the log. Counts after every step are written to funnel_receipts.tsv.
Inputs : catalog TSV.gz (registered: trexplorer_catalog), existing genotyped-locus BED (gc_rich_mappable_loci_bed).
Outputs (OUT dir): funnel_receipts.tsv, locus_flags.tsv (all GC-rich loci with the flag of every step), loci_to_genotype.tsv, report.txt
Usage  : python 00_locus_funnel.py CATALOG_TSV_GZ GENOTYPED_BED OUT_DIR
"""
import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "config")); from config_inputs import INPUTS
import sys, os, pandas as pd
GC_MIN = 0.75                    # step 1: GC fraction of the CANONICAL motif >= GC_MIN
MOTIF_LEN_MIN = 2   # step 2b: canonical motif length >= 2 (tandem repeat; single-base runs excluded -- user decision 2026-12-18)
MAP_MIN = 0.8                    # step 2: FlanksAndLocusMappability >= MAP_MIN (= minimum seen in the previously genotyped table; original rule undocumented)
CHROMS = {"chr%d" % i for i in range(1, 23)} | {"chrX"}   # step 3: genotypable = autosomes + X (chrY gave no TRGT calls in any person), motif present
COLS = ["chrom","start_0based","end_1based","LocusId","MotifSize","ReferenceMotif","CanonicalMotif","ReferenceRepeatPurity","NsInFlanks",
        "FlanksAndLocusMappability","TRsInRegion","VariationCluster","Source","ReferenceRegionSize"]
def gc(m): return sum(ch in "GC" for ch in m) / max(1, len(m))
def main(cat, geno, out):
    import hashlib; h = hashlib.md5()
    with open(cat, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 24), b""): h.update(blk)
    assert h.hexdigest() == INPUTS["trexplorer_catalog"]["md5"], "catalog md5 mismatch"; print("catalog md5 verified", h.hexdigest(), flush=True)
    os.makedirs(out, exist_ok=True); rep = []; rec = []
    def log(s): print(s, flush=True); rep.append(s)
    log("rules: GC_MIN=%s (canonical motif) MAP_MIN=%s CHROMS=chr1-22,X" % (GC_MIN, MAP_MIN))
    n0 = 0; keep = []
    for ch in pd.read_csv(cat, sep="\t", usecols=COLS, dtype=str, chunksize=500000):
        n0 += len(ch); ch["motif_gc"] = ch.CanonicalMotif.fillna("").map(gc)
        keep.append(ch[ch.motif_gc >= GC_MIN]); print("read", n0, flush=True)
    rec.append(("0 catalog loci", n0))
    c = pd.concat(keep, ignore_index=True); rec.append(("1 GC-rich (canonical motif GC >= %s)" % GC_MIN, len(c)))
    c["map"] = pd.to_numeric(c.FlanksAndLocusMappability, errors="coerce"); c["mappable"] = c["map"] >= MAP_MIN
    rec.append(("2 mappable (>= %s)" % MAP_MIN, int(c.mappable.sum())))
    c["motif_len"] = c.CanonicalMotif.fillna("").str.len(); c["motif_ok"] = c.motif_len >= MOTIF_LEN_MIN
    rec.append(("2b motif length >= %d (of mappable)" % MOTIF_LEN_MIN, int((c.mappable & c.motif_ok).sum())))
    c["genotypable"] = c.mappable & c.chrom.isin(CHROMS) & c.ReferenceMotif.fillna("").str.len().gt(0) & c.motif_ok
    rec.append(("3 genotypable (chr1-22,X, motif present)", int(c.genotypable.sum())))
    g = pd.read_csv(geno, sep="\t", header=None, dtype=str); g["key"] = g[0] + ":" + g[1] + "-" + g[2]
    gset = set(zip(g.key, g[4]))
    c["key"] = c.chrom + ":" + c.start_0based + "-" + c.end_1based
    c["already_genotyped"] = [(k, m) in gset or (k, r) in gset for k, m, r in zip(c.key, c.CanonicalMotif, c.ReferenceMotif)]
    ng = len(set(zip(g.key, g[4]))); matched = c.already_genotyped.sum()
    rec.append(("4 existing genotyped table rows (unique key+motif)", ng))
    rec.append(("4a ... of which GC-rich catalog loci (any mappability)", int(matched)))
    rec.append(("4b ... of which also genotypable", int((c.already_genotyped & c.genotypable).sum())))
    rec.append(("4c existing genotyped loci NOT GC-rich or not matched in catalog", ng - int(matched)))
    c["to_genotype"] = c.genotypable & ~c.already_genotyped
    rec.append(("5 genotypable and NOT yet genotyped = TO GENOTYPE", int(c.to_genotype.sum())))
    pd.DataFrame(rec, columns=["step", "n"]).to_csv(os.path.join(out, "funnel_receipts.tsv"), sep="\t", index=False)
    for s, n in rec: log("%-70s %d" % (s, n))
    c.drop(columns=["key"]).to_csv(os.path.join(out, "locus_flags.tsv"), sep="\t", index=False)
    c[c.to_genotype].drop(columns=["key"]).to_csv(os.path.join(out, "loci_to_genotype.tsv"), sep="\t", index=False)
    open(os.path.join(out, "report.txt"), "w").write("\n".join(rep) + "\n"); log("FUNNEL DONE")
if __name__ == "__main__":
    # usage: python 00_locus_funnel.py OUT_DIR   (inputs come from config/config_inputs.py, not from the command line)
    main(INPUTS["trexplorer_catalog"]["path"], INPUTS["gc_rich_mappable_loci_bed"]["path"], sys.argv[1])
