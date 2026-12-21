"""00d_apply_gc_filter.py -- stage 00d of Fig 1: keep only genotyped loci that pass the stated GC-rich rule (00c).
Input : genotyped-locus BED (pilot/gc_rich_mappable_loci.bed) and 00c output gc_rich_filtered_loci.tsv (loci passing: motif GC>=0.75, mappability>=0.8).
Output: filtered BED with the same columns (rows whose chrom:start-end is in the passing set) and a log line with counts. No re-genotyping: the genotype arrays keep their row order, so the output also writes the kept row indices.
Usage : python 00d_apply_gc_filter.py GENO_BED PASSING_TSV OUT_BED
"""
import sys, pandas as pd
def main(geno, passing, out):
    g = pd.read_csv(geno, sep="\t", header=None, dtype=str)
    p = pd.read_csv(passing, sep="\t", dtype=str, usecols=["chrom","start_0based","end_1based"])
    keep = set(p.chrom + ":" + p.start_0based + "-" + p.end_1based)
    key = g[0] + ":" + g[1] + "-" + g[2]
    m = key.isin(keep).values
    print("genotyped rows %d ; pass GC>=0.75 & mappability>=0.8: %d ; dropped %d" % (len(g), m.sum(), (~m).sum()))
    g[m].to_csv(out, sep="\t", header=False, index=False)
    pd.DataFrame({"row_index_in_genotyped_table": [i for i, k in enumerate(m) if k]}).to_csv(out + ".kept_rows.csv", index=False)
    print("APPLY DONE", flush=True)
if __name__ == "__main__":
    main(*sys.argv[1:4])
