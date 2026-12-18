"""Stage 10: map the variable-locus set (89,750 screening numbering) to the 12,034-locus scan numbering.
Input : stages_fig2_robust_draft/outputs/fig1/variable_repeat_flags_new.csv (robust variable rule, bed_idx, chrom, s, e, variable)
        inputs/trgt_v2/adv12034.trgt.bed (rows = scan numbering used by the CpG-first matrices)
Output: stages/outputs/tables/variable_loci_scan_map.csv  (one row per variable locus; scan_row blank if not in the 12,034 set)
        stages/outputs/tables/variable_loci_scan_map_summary.txt
        stages/outputs/tables/variable_loci_scan_map.manifest.json
Match is exact on chrom, start, end. Autosomes flagged in column autosomal."""
import os, sys, json, hashlib, datetime
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
PIPE = os.path.dirname(REPO)
FLAGS = REPO + "/stages_fig2_robust_draft/outputs/fig1/variable_repeat_flags_new.csv"
BED = PIPE + "/inputs/trgt_v2/adv12034.trgt.bed"
OUTD = HERE + "/outputs/tables/"
os.makedirs(OUTD, exist_ok=True)
v = pd.read_csv(FLAGS)
v = v[v["variable"].astype(bool)].copy()
v["chrom"] = v["chrom"].astype(str)
v["autosomal"] = v["chrom"].str.replace("chr", "").isin([str(i) for i in range(1, 23)])
b = pd.read_csv(BED, sep=chr(9), header=None, usecols=[0, 1, 2])
b.columns = ["chrom", "s", "e"]
b["chrom"] = b["chrom"].astype(str)
b["scan_row"] = range(len(b))
m = v.merge(b, on=["chrom", "s", "e"], how="left")
m["in_scan_set"] = m["scan_row"].notna()
cols = ["bed_idx", "chrom", "s", "e", "autosomal", "scan_row", "in_scan_set"]
m[cols].to_csv(OUTD + "variable_loci_scan_map.csv", index=False)
a = m[m.autosomal]
lines = ["variable loci (all chromosomes): %d" % len(m),
         "variable loci (autosomal): %d" % len(a),
         "autosomal in 12,034 scan set: %d" % int(a.in_scan_set.sum()),
         "autosomal NOT in scan set (need BAM scan): %d" % int((~a.in_scan_set).sum())]
open(OUTD + "variable_loci_scan_map_summary.txt", "w").write(chr(10).join(lines) + chr(10))
print(chr(10).join(lines))
man = {"script": os.path.basename(__file__), "script_md5": hashlib.md5(open(__file__, "rb").read()).hexdigest(),
       "inputs": [FLAGS, BED], "utc": datetime.datetime.utcnow().isoformat()}
open(OUTD + "variable_loci_scan_map.manifest.json", "w").write(json.dumps(man) + chr(10))
