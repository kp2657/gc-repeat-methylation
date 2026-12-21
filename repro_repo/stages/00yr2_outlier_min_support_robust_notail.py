#!/usr/bin/env python3
"""Stage 00y (outlier support filter, decided 2026-12-14): an outlier call needs at least MINFAR_FRAC (0.01%) of alleles on the far side of the rule that fired.
Usage: python 00y_outlier_min_support.py A0_DIR BED SCREEN_IN SCREEN_OUT
Far alleles: ratio arm = alleles >= 5 x p90 ; gap arm = alleles at/above the value that ends the largest gap above the median.
min far alleles = ceil(MINFAR_FRAC * n_alleles).  supported = (ratio>=5 and n_far_ratio>=min) or (gap>=5 and n_far_gap>=min).
Writes SCREEN_OUT = SCREEN_IN with outlier_raw (old flag), n_far_ratio, n_far_gap, min_far, and outlier replaced by the supported flag."""
import sys, os, math, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + "/")
import fig1_rules_robust2 as FR
A0, BED, IN, OUT = sys.argv[1:5]
MINFAR_FRAC = 1e-4; THRESH = 5.0
d = pd.read_csv(IN)
a1 = np.load(A0 + "/a1.npy", mmap_mode="r"); a2 = np.load(A0 + "/a2.npy", mmap_mode="r")
d["outlier_raw"] = d["outlier"].astype(bool)
nfr = np.full(len(d), -1); nfg = np.full(len(d), -1); mn = np.full(len(d), -1)
idx = np.where(d.outlier_raw.values)[0]
for k, i in enumerate(idx):
    r = d.iloc[i]; b = int(r.bed_idx)
    a = np.concatenate([a1[b], a2[b]]).astype(float); a = a[a > 0]
    p90 = np.percentile(a, 90); med = np.median(a)
    m = math.ceil(MINFAR_FRAC * len(a)); mn[i] = m
    nfr[i] = int((a >= THRESH * p90).sum())
    u = np.unique(a[a > med])
    if len(u) >= 2:
        dg = np.diff(np.concatenate([[med], u])); j = int(dg.argmax()); nfg[i] = int((a >= u[j]).sum())
    else:
        nfg[i] = 0
    if k % 4000 == 0: print(k, len(idx), flush=True)
d["n_far_ratio"] = nfr; d["n_far_gap"] = nfg; d["min_far"] = mn
sup = d.outlier_raw.values & (((d.ratio.values >= THRESH) & (nfr >= mn)) | ((d.gap.values >= THRESH) & (nfg >= mn)))
d["outlier"] = sup
# variable with the far tail removed (2026-12-14): for loci that are variable AND supported outliers, drop the alleles beyond the rule that fired and re-test the variable rule on the remainder.
d["variable_raw"] = d["variable"].astype(bool)
d["variable_core"] = False
for i in np.where(sup & d.variable.astype(bool).values)[0]:
    r = d.iloc[i]; b = int(r.bed_idx)
    a = np.concatenate([a1[b], a2[b]]).astype(float); a = a[a > 0]
    p90 = np.percentile(a, 90); med = np.median(a); u = np.unique(a[a > med]); cut = np.inf
    if r.ratio >= THRESH and nfr[i] >= mn[i]: cut = min(cut, THRESH * p90)
    if r.gap >= THRESH and nfg[i] >= mn[i] and len(u) >= 2:
        dg = np.diff(np.concatenate([[med], u])); cut = min(cut, u[int(dg.argmax())])
    d.iloc[i, d.columns.get_loc("variable_core")] = bool(FR.variable(a[a < cut], int(r.motif_len))[0])
d["variable"] = d["variable_raw"] & ~(sup & ~d["variable_core"].values)  # drop variable calls that rely on the outlier tail
d.to_csv(OUT, index=False)
print("variable_core among both", int(d.variable_core.sum()))
print("variable final", int(d.variable.sum()), "dropped", int((d.variable_raw & ~d.variable).sum()))
print("outlier raw", int(d.outlier_raw.sum()), "supported", int(sup.sum()), "variable", int(d.variable.sum()), "both(raw variable)", int((sup & d.variable_raw.values).sum()))
