#!/usr/bin/env python3
"""Fig 3 stage 44c: per-person maximum read-resolved allele length at every packed locus (input to 12d).
Alleles pooled from common_cloud_INTERNAL.csv and cand_alleles_INTERNAL.csv (dedup person,bed_idx,hp). NaN = person has no read-resolved allele at the locus.
Env: F3_OUT, F23_OUT. Out: F23_OUT/len_f3mx.npy (loci in locus_packed_map order x persons in persons_analysis order)"""
import os, numpy as np, pandas as pd
E = os.environ; C = E["F3_OUT"].rstrip("/") + "/"; F = E["F23_OUT"].rstrip("/") + "/"
mp = pd.read_csv(F + "locus_packed_map.csv"); pers = pd.read_csv(F + "persons_analysis.csv")
row = {int(b): i for i, b in enumerate(mp.bed_idx)}; pid = {int(p): j for j, p in enumerate(pers.person)}
cols = ["person", "bed_idx", "hp", "len_bp"]
a = pd.concat([pd.read_csv(C + "common_cloud_INTERNAL.csv", usecols=cols), pd.read_csv(C + "cand_alleles_INTERNAL.csv", usecols=cols)])
a = a.drop_duplicates(["person", "bed_idx", "hp"])
a = a[a.bed_idx.isin(row) & a.person.isin(pid)]
g = a.groupby(["bed_idx", "person"]).len_bp.max().reset_index()
M = np.full((len(mp), len(pers)), np.nan, dtype=np.float32)
M[g.bed_idx.map(row).values, g.person.map(pid).values] = g.len_bp.values.astype(np.float32)
np.save(F + "len_f3mx.npy", M)
print("loci", M.shape[0], "persons", M.shape[1], "loci with >=10 resolved", int((np.isfinite(M).sum(1) >= 10).sum()), "median resolved persons", float(np.median(np.isfinite(M).sum(1))))
