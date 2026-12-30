"""Allele-level points for the site's Fig 3 style dot plot (no person or haplotype identifiers).
Input: common_cloud_INTERNAL.csv and cand_alleles_INTERNAL.csv (person, bed_idx, hp, len_bp, m); only len_bp and m are used.
Per locus listed as selected in fig3_bins.json: repeat length in motif units (1 decimal) and window methylation (2 decimals); at most NC common alleles (random sample) plus all other alleles up to NT.
Env: F3_CHAIN, BINS_JSON, SITE_OUT. Writes fig3_dots.json {bed_idx: {c: [[units, m], ...], k: cutoff in units}}."""
import os, json, numpy as np, pandas as pd
C = os.environ["F3_CHAIN"].rstrip("/") + "/"; NC, NT = 350, 1500
rng = np.random.default_rng(1)
B = json.load(open(os.environ["BINS_JSON"]))["loci"]; B = {l["bed_idx"]: l for l in B if l["selected"]}
cm = pd.read_csv(C + "common_cloud_INTERNAL.csv")[["bed_idx", "len_bp", "m"]].dropna(); ca = pd.read_csv(C + "cand_alleles_INTERNAL.csv")[["bed_idx", "len_bp", "m"]].dropna()
out = {}
for b, l in B.items():
    k = len(l["motif"]); c = cm[cm.bed_idx == b]; a = ca[ca.bed_idx == b]
    if len(c) > NC: c = c.iloc[rng.choice(len(c), NC, replace=False)]
    x = pd.concat([c, a]).drop_duplicates()
    if len(x) > NT: x = x.iloc[rng.choice(len(x), NT, replace=False)]
    x = x[x.len_bp > 0]
    out[str(b)] = dict(k=round(l["cutoff_bp"] / k, 1), c=[[round(u / k, 1), round(m, 2)] for u, m in zip(x.len_bp, x.m)])
json.dump(out, open(os.path.join(os.environ["SITE_OUT"], "fig3_dots.json"), "w"), separators=(",", ":"))
print(len(out), "loci", sum(len(v["c"]) for v in out.values()), "points")
