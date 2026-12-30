"""Aggregate allele length vs window methylation for the Fig 3 example-style plots on the site.
Input: common_cloud_INTERNAL.csv (sample of common alleles) and cand_alleles_INTERNAL.csv (all alleles beyond the cutoff),
columns person, bed_idx, hp, len_bp, m. Person IDs are never written.
Alleles of a locus are sorted by length and split into equal-count groups of at least 20 alleles (at most 60 groups).
Each group: n, shortest and longest length, median length, mean/p10/p90 methylation, share at or beyond the scan cutoff.
Env: F3_CHAIN (dir with the two INTERNAL csvs), CUTOFF_JSON (fig3_alleles.json), SITE_OUT. Writes fig3_bins.json."""
import os, json, numpy as np, pandas as pd
C = os.environ["F3_CHAIN"].rstrip("/") + "/"; OUT = os.environ["SITE_OUT"]
a = pd.read_csv(C + "cand_alleles_INTERNAL.csv")[["bed_idx", "len_bp", "m"]]; c = pd.read_csv(C + "common_cloud_INTERNAL.csv")[["bed_idx", "len_bp", "m"]]
al = pd.concat([c, a], ignore_index=True)
meta = json.load(open(os.environ["CUTOFF_JSON"]))["loci"]
out = []
for l in meta:
    co = l["cutoff_bp"]
    if co is None: continue
    x = al[al.bed_idx == l["bed_idx"]].dropna().sort_values("len_bp")
    n = len(x)
    if n < 60: continue
    k = min(60, n // 20); idx = np.array_split(np.arange(n), k)
    L = x.len_bp.values; M = x.m.values; bins = []
    for ii in idx:
        bins.append([int(len(ii)), float(L[ii[0]]), float(L[ii[-1]]), float(np.median(L[ii])), round(float(M[ii].mean()), 3),
                     round(float(np.percentile(M[ii], 10)), 3), round(float(np.percentile(M[ii], 90)), 3), round(float((L[ii] >= co).mean()), 3)])
    out.append(dict(bed_idx=l["bed_idx"], locus=l["locus"], chrom=l["chrom"], start=l["start"], end=l["end"], direction=l["direction"], cutoff_bp=co, motif=l["motif"], n_alleles=int(n), bins=bins))
json.dump(dict(columns=["n", "len_min", "len_max", "len_median", "m_mean", "m_p10", "m_p90", "share_beyond_cutoff"], n_loci=len(out), loci=out),
          open(os.path.join(OUT, "fig3_bins.json"), "w"), separators=(",", ":"))
print("bins", len(out), "min n/bin", min(b[0] for o in out for b in o["bins"]))
