#!/usr/bin/env python3
"""Fig 3 stage 31b: per-locus Fig 1 cut for outlier ALLELES (decided 2026-12-21).
An allele is an outlier allele only if it lies on the far side of the rule that made the locus a Fig 1 outlier:
cut = min( 5 x p90 if the ratio arm fired and has min_far alleles beyond it , the value ending the largest gap above the median if the gap arm fired and has min_far alleles beyond it ).
Same arrays (all persons, both alleles, bp) and same support filter as stage 00yr2.
Env: F3_UNIV (universe_ml2_inputs), F3_SCREEN (fig1 screen_supported csv, default ~/fig1_run/screen_supported_robust2.csv), F3_OUT. Out: F3_OUT/f1cut_per_locus.csv (bed_idx, p90_bp, med_bp, cut_bp, n_far, n_alleles)."""
import os, numpy as np, pandas as pd
E = os.environ; T = 5.0
s = pd.read_csv(E.get("F3_SCREEN", os.path.expanduser("~/fig1_run/screen_supported_robust2.csv"))); s = s[s.outlier.astype(bool)]
a1 = np.load(os.path.join(E["F3_UNIV"], "a1.npy"), mmap_mode="r"); a2 = np.load(os.path.join(E["F3_UNIV"], "a2.npy"), mmap_mode="r")
rows = []
for _, r in s.iterrows():
    b = int(r.bed_idx); a = np.concatenate([a1[b], a2[b]]).astype(float); a = a[a > 0]
    p90 = np.percentile(a, 90); med = np.median(a); u = np.unique(a[a > med]); cut = np.inf
    if r.ratio >= T and r.n_far_ratio >= r.min_far: cut = min(cut, T * p90)
    if r.gap >= T and r.n_far_gap >= r.min_far and len(u) >= 2:
        dg = np.diff(np.concatenate([[med], u])); cut = min(cut, u[int(dg.argmax())])
    rows.append((b, p90, med, cut, int((a >= cut).sum()), len(a)))
c = pd.DataFrame(rows, columns=["bed_idx", "p90_bp", "med_bp", "cut_bp", "n_far", "n_alleles"])
c.to_csv(os.path.join(E["F3_OUT"], "f1cut_per_locus.csv"), index=False)
print("f1 cut loci", len(c), "median cut/p90", round(float((c.cut_bp / c.p90_bp).replace(np.inf, np.nan).median()), 2), flush=True)
