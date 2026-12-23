#!/usr/bin/env python3
"""Fig 3 stage 44b: exposure arm f3th from the length-threshold scan (primary Fig 3 exposure).
For each scan-called locus (BH q<=0.05, |max diff|>=0.1; threshold_scan_p90_min3_called.csv, called==True), the person exposure is
binary: 1 = person has a read-resolved allele with length >= the locus onset cutoff (onset_t), 0 = resolved person with all alleles below it,
NaN = person with no read-resolved allele at the locus. Alleles pooled from common_cloud_INTERNAL.csv and cand_alleles_INTERNAL.csv (dedup person,hp).
Env: F3_OUT, F23_OUT, F3_MINCAR (3). Out: F23_OUT/len_f3th.npy, F3_OUT/exposure_f3th_loci.csv"""
import os, numpy as np, pandas as pd
E = os.environ; C = E["F3_OUT"].rstrip("/") + "/"; F = E["F23_OUT"].rstrip("/") + "/"; MINC = int(E.get("F3_MINCAR", 3))
mp = pd.read_csv(F + "locus_packed_map.csv"); pers = pd.read_csv(F + "persons_analysis.csv")
row = {int(b): i for i, b in enumerate(mp.bed_idx)}; pid = {int(p): j for j, p in enumerate(pers.person)}
t = pd.read_csv(C + "threshold_scan_p90_min3_called.csv"); t = t[t.called.astype(str).str.lower() == "true"]
t = t[t.bed_idx.isin(row)]
cols = ["person", "bed_idx", "hp", "len_bp"]
a = pd.concat([pd.read_csv(C + "common_cloud_INTERNAL.csv", usecols=cols), pd.read_csv(C + "cand_alleles_INTERNAL.csv", usecols=cols)])
a = a.drop_duplicates(["person", "bed_idx", "hp"]); a = a[a.bed_idx.isin(t.bed_idx)]
mx = a.groupby(["bed_idx", "person"]).len_bp.max().reset_index()
on = dict(zip(t.bed_idx.astype(int), t.onset_t.astype(float)))
full = np.full((len(mp), len(pers)), np.nan, dtype=np.float32); keep = []
for b, g in mx.groupby("bed_idx"):
    b = int(b); cut = on[b]
    v = np.full(len(pers), np.nan, dtype=np.float32)
    for p, l in zip(g.person, g.len_bp):
        if int(p) in pid: v[pid[int(p)]] = 1.0 if l >= cut else 0.0
    nc = int((v == 1).sum()); nn = int((v == 0).sum())
    if nc >= MINC and nn >= MINC: full[row[b]] = v; keep.append((b, nc, nn, cut))
np.save(F + "len_f3th.npy", full)
pd.DataFrame(keep, columns=["bed_idx", "n_carriers", "n_noncarriers", "onset_t"]).to_csv(C + "exposure_f3th_loci.csv", index=False)
print("called", len(t), "kept loci", len(keep), "median carriers", float(np.median([k[1] for k in keep])))
