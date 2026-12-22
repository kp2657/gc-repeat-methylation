#!/usr/bin/env python3
"""Fig 3 stage 44d: freeze the 12d cutoff per locus into the binary exposure arm f3tw (input to 12c ancestry slopes and 13 fine-mapping).
Per scanned locus (scan_f3tw status ok): 1 = person max read-resolved allele length >= chosen cutoff, 0 = resolved person below it, NaN = unresolved.
Env: F23_OUT. Out: F23_OUT/len_f3tw.npy, F23_OUT/f3tw_cutoffs.csv"""
import os, glob, numpy as np, pandas as pd
F = os.environ["F23_OUT"].rstrip("/") + "/"
mp = pd.read_csv(F + "locus_packed_map.csv"); row = {int(b): i for i, b in enumerate(mp.bed_idx)}
L = np.load(F + "len_f3mx.npy", mmap_mode="r")
d = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(F + "scan_f3tw/*.csv"))]); d = d[d.status == "ok"].drop_duplicates("bed_idx")
full = np.full(L.shape, np.nan, dtype=np.float32)
for b, c in zip(d.bed_idx.astype(int), d.cutoff):
    v = np.asarray(L[row[b]], dtype=np.float32); ok = np.isfinite(v)
    out = np.full(v.shape, np.nan, dtype=np.float32); out[ok] = (v[ok] >= c).astype(np.float32); full[row[b]] = out
np.save(F + "len_f3tw.npy", full); d[["bed_idx", "cutoff", "n_carriers", "n_cuts", "p", "stat"]].to_csv(F + "f3tw_cutoffs.csv", index=False)
print("loci", len(d), "median carriers", float(d.n_carriers.median()))
