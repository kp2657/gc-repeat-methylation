"""00b_catalog_slim.py  --  stage 00b of Fig 1.
Why: the TRExplorer catalog TSV (5.66 M loci x 289 columns, 2.6 GB) is too wide to filter repeatedly.
What: reads ONLY the columns the GC-rich filter needs and writes a slim table (one row per catalog locus).
Input : catalog TSV.gz registered in config/config_inputs.py as trexplorer_catalog (md5-checked).
Output: pilot/catalog/catalog_slim.tsv.gz   (locus-level; no person data)
Usage : python 00b_catalog_slim.py IN_TSV_GZ OUT_TSV_GZ
"""
import sys, pandas as pd
COLS = ["chrom","start_0based","end_1based","LocusId","ReferenceRegionSize","MotifSize","ReferenceMotif","CanonicalMotif",
        "NumRepeatsInReference","ReferenceRepeatPurity","NsInFlanks","TRsInRegion","Source","FlanksAndLocusMappability","VariationCluster"]
def main(inp, out):
    n = 0; first = True
    for ch in pd.read_csv(inp, sep="\t", usecols=COLS, dtype=str, chunksize=500000, compression="gzip"):
        n += len(ch)
        ch[COLS].to_csv(out, sep="\t", index=False, mode="w" if first else "a", header=first, compression="gzip" if False else None)
        first = False
        print("rows", n, flush=True)
    print("SLIM DONE rows", n, flush=True)
if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
