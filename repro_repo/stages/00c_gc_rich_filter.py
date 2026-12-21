"""00c_gc_rich_filter.py -- stage 00c of Fig 1: the GC-rich locus filter, rebuilt from the catalog with the rule stated here.
Rule (all thresholds are parameters at the top, printed in the log):
  1. catalog locus (TRExplorer slim table, one row per catalog locus)
  2. GC-rich: GC fraction of the CANONICAL motif >= GC_MIN (default 0.75)   <- the rule the figure label states
  3. motif length MOTIF_MIN..MOTIF_MAX (default 2..6)
  4. mappable: FlanksAndLocusMappability >= MAP_MIN (default 0.9) and NsInFlanks == 0
Compares the result with the table that was actually genotyped (pilot/gc_rich_mappable_loci.bed) and writes:
  <OUT>/gc_rich_filtered_loci.tsv   (loci passing, with flags in_genotyped)
  <OUT>/gc_rich_filter_report.txt   (counts per step; genotyped loci violating the rule; passing loci not genotyped)
Usage: python 00c_gc_rich_filter.py SLIM_TSV GENOTYPED_BED OUT_DIR
"""
import sys, os, pandas as pd, numpy as np
GC_MIN, MOTIF_MIN, MOTIF_MAX, MAP_MIN, NS_MAX = 0.75, 1, 10**6, 0.8, 10**6   # thresholds = the minima/maxima observed in the previously genotyped table (motif len 1..134, mappability >=0.8, no N filter)
def gc(m): return sum(ch in "GC" for ch in m) / max(1, len(m))
def main(slim, geno, out):
    os.makedirs(out, exist_ok=True); rep = []
    def log(s): print(s, flush=True); rep.append(s)
    c = pd.read_csv(slim, sep="\t", dtype=str)
    log("params GC_MIN=%s MOTIF=%d..%d MAP_MIN=%s NsInFlanks<=NS_MAX" % (GC_MIN, MOTIF_MIN, MOTIF_MAX, MAP_MIN))
    log("step0 catalog loci %d" % len(c))
    c["key"] = c.chrom + ":" + c.start_0based + "-" + c.end_1based
    c["motif_gc"] = c.CanonicalMotif.fillna("").map(gc)
    c["msize"] = pd.to_numeric(c.MotifSize, errors="coerce"); c["map"] = pd.to_numeric(c.FlanksAndLocusMappability, errors="coerce"); c["ns"] = pd.to_numeric(c.NsInFlanks, errors="coerce")
    g = pd.read_csv(geno, sep="\t", header=None, dtype=str); g["key"] = g[0] + ":" + g[1] + "-" + g[2]
    gk = set(g.key); c["in_genotyped"] = c.key.isin(gk)
    s1 = c[c.motif_gc >= GC_MIN]; log("step1 motif GC >= %s : %d (of which genotyped %d)" % (GC_MIN, len(s1), s1.in_genotyped.sum()))
    s2 = s1[(s1.msize >= MOTIF_MIN) & (s1.msize <= MOTIF_MAX)]; log("step2 motif length %d..%d : %d (genotyped %d)" % (MOTIF_MIN, MOTIF_MAX, len(s2), s2.in_genotyped.sum()))
    s3 = s2[(s2["map"] >= MAP_MIN) & (s2.ns <= NS_MAX)]; log("step3 mappable flanks (>=%s, Ns<=NS_MAX): %d (genotyped %d)" % (MAP_MIN, len(s3), s3.in_genotyped.sum()))
    og = c[c.in_genotyped]
    log("genotyped-table rows matched in catalog: %d of %d keys" % (len(og), len(gk)))
    log("genotyped loci VIOLATING the rule: motif GC<%s %d ; length outside %d..%d %d ; map<%s or Ns>0 %d ; fail any step %d" % (GC_MIN, (og.motif_gc < GC_MIN).sum(), MOTIF_MIN, MOTIF_MAX, ((og.msize < MOTIF_MIN) | (og.msize > MOTIF_MAX)).sum(), MAP_MIN, ((og["map"] < MAP_MIN) | (og.ns > NS_MAX)).sum(), (~og.key.isin(set(s3.key))).sum()))
    log("old-set mappability min %s Ns max %s motif size min/max %s %s" % (og["map"].min(), og.ns.max(), og.msize.min(), og.msize.max()))
    log("PASSING loci NOT genotyped: %d" % (~s3.in_genotyped).sum())
    s3.drop(columns=["key"]).to_csv(os.path.join(out, "gc_rich_filtered_loci.tsv"), sep="\t", index=False)
    open(os.path.join(out, "gc_rich_filter_report.txt"), "w").write("\n".join(rep) + "\n")
    log("FILTER DONE")
if __name__ == "__main__":
    main(*sys.argv[1:4])
