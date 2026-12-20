#!/usr/bin/env python3
"""Fig 2/3 stage 10: map every autosomal variable-or-outlier locus (Fig 1 numbering = screen bed_idx) to the packed per-CpG set that holds its +-1 kb window, and sanity-check coverage.
Inputs (env, set by run_fig2.py/run_fig3.py from config): F23_SCREEN (screen_supported_robust2.csv), F23_BED_OLD, F23_BED_NEW1, F23_BED_NEW2 (TRGT beds of the three fetched locus sets),
F23_PACK_OLD, F23_PACK_NEW1, F23_PACK_NEW2 (packed dirs), F23_OUT (output dir), F23_NCHECK (persons to sample, default 200).
Out: locus_packed_map.csv (bed_idx, chrom, start, end, packed_set, variable, outlier, ncpg_window_median, frac_persons_with_cpg)."""
import os, sys, numpy as np, pandas as pd
E = os.environ; OUT = E["F23_OUT"]; os.makedirs(OUT, exist_ok=True); W = 1000
CH = {"chr%d" % i: i for i in range(1, 23)}
s = pd.read_csv(E["F23_SCREEN"]); s = s[~s.chrom.isin(["chrX", "chrY"]) & ((s.variable == True) | (s.outlier == True))].copy()
def keys(p):
    d = pd.read_csv(p, sep="\t", header=None, usecols=[0, 1]); return set(zip(d[0], d[1]))
K = {"new2": keys(E["F23_BED_NEW2"]), "new1": keys(E["F23_BED_NEW1"]), "old": keys(E["F23_BED_OLD"])}
P = {"old": E["F23_PACK_OLD"], "new1": E["F23_PACK_NEW1"], "new2": E["F23_PACK_NEW2"]}
def setof(c, st):
    for n in ("old", "new1", "new2"):
        if (c, st) in K[n]: return n
    return "none"
s["packed_set"] = [setof(c, st) for c, st in zip(s.chrom, s.start)]
ends = pd.read_csv(os.path.join(os.path.dirname(E["F23_SCREEN"]), "screen_bed_motifs.bed"), sep="\t", header=None, usecols=[0, 1, 2]); ends.columns = ["c", "s", "e"]
em = {(c, a): b for c, a, b in zip(ends.c, ends.s, ends.e)}
s["end"] = [em.get((c, st), st) for c, st in zip(s.chrom, s.start)]
print("loci", len(s), s.packed_set.value_counts().to_dict(), flush=True)
rng = np.random.default_rng(1); NC = int(E.get("F23_NCHECK", 200))
files = {n: sorted(f for f in os.listdir(P[n]) if f.endswith(".npy") and not f.endswith(".off.npy")) for n in P}
samp = {n: list(rng.choice(files[n], min(NC, len(files[n])), replace=False)) for n in P}
med = np.full(len(s), np.nan); frac = np.zeros(len(s)); idx = {n: np.where(s.packed_set.values == n)[0] for n in P}
for n in P:
    ii = idx[n]
    if len(ii) == 0: continue
    cnt = np.zeros((len(ii), len(samp[n])), dtype=np.int32)
    ch = np.array([CH[c] for c in s.chrom.values[ii]]); st = s.start.values[ii] - W; en = s["end"].values[ii] + W
    for k, f in enumerate(samp[n]):
        a = np.load(os.path.join(P[n], f), mmap_mode="r"); off = np.load(os.path.join(P[n], f.replace(".npy", ".off.npy")))
        for r in range(len(ii)):
            c = ch[r]; seg = a[off[c - 1]:off[c]] if off[c] > off[c - 1] else a[:0]
            if len(seg) == 0: continue
            pos = seg["pos"]; lo = np.searchsorted(pos, st[r]); hi = np.searchsorted(pos, en[r])
            cnt[r, k] = len(np.unique(pos[lo:hi]))
    med[ii] = np.median(cnt, axis=1); frac[ii] = (cnt > 0).mean(1)
    print(n, "checked", len(ii), "loci x", len(samp[n]), "persons", flush=True)
s["ncpg_window_median"] = med; s["frac_persons_with_cpg"] = frac
s[["bed_idx", "chrom", "start", "end", "packed_set", "variable", "outlier", "ncpg_window_median", "frac_persons_with_cpg"]].to_csv(os.path.join(OUT, "locus_packed_map.csv"), index=False)
print("none:", int((s.packed_set == "none").sum()), "no-CpG loci (median 0):", int((s.ncpg_window_median == 0).sum()))
