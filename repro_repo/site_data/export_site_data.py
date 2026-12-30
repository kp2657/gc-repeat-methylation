"""Export aggregate-only data for the GitHub Pages site (docs/data/).

Writes two small JSON files. No person IDs and no person-level values.
  fig3_alleles.json : the 300 Fig 3 loci. Exact allele-length counts per locus (unit = allele, all persons,
                      both haplotypes; missing calls dropped), the Fig 3 length cutoff, direction (gain/loss).
  fig2_curves.json  : the Fig 2 loci with at least 4 length groups (606). Mean window methylation by summed repeat length
                      level (levels with >= 20 persons only, as in the classification), plus the call.

Env: F3_UNIV  universe_ml2_inputs dir (a1.npy, a2.npy, locus_table_ml2.tsv)
     F3_FINAL finemap_f3tw_final_both095.csv (300 Fig 3 loci)
     F23_OUT  locked Fig 2/3 out dir (final_sumvo_gain/loss.csv, example data)
     SITE_OUT output dir (docs/data)
"""
import os, sys, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "fig23")); import lib_panels as LP
U = os.environ["F3_UNIV"].rstrip("/") + "/"; OUT = os.environ["SITE_OUT"]; os.makedirs(OUT, exist_ok=True)
MINN = 20
lt = pd.read_csv(U + "locus_table_ml2.tsv", sep="\t", usecols=["new_index", "LocusId", "chrom", "start_0based", "end_1based", "CanonicalMotif"]).set_index("new_index")
def meta(b):
    r = lt.loc[int(b)]
    return dict(bed_idx=int(b), locus=str(r.LocusId), chrom=str(r.chrom), start=int(r.start_0based), end=int(r.end_1based), motif=str(r.CanonicalMotif))

# ---- Fig 3: allele length counts
a1 = np.load(U + "a1.npy", mmap_mode="r"); a2 = np.load(U + "a2.npy", mmap_mode="r")
f3 = pd.read_csv(os.environ["F3_FINAL"])
rows = []
for _, r in f3.iterrows():
    b = int(r.bed_idx); v = np.concatenate([np.asarray(a1[b]), np.asarray(a2[b])]); v = v[v > 0]
    lv, ct = np.unique(v, return_counts=True)
    d = meta(b); d.update(direction="gain" if r.sign > 0 else "loss", cutoff_bp=(float(r.cutoff) if r.cutoff > 0 else None),
                          n_alleles=int(len(v)), counts=[[int(x), int(c)] for x, c in zip(lv, ct)])
    rows.append(d)
json.dump(dict(unit="bp (allele length), counts are alleles", n_loci=len(rows), loci=rows), open(os.path.join(OUT, "fig3_alleles.json"), "w"), separators=(",", ":"))

# ---- Fig 2: methylation by length
F23 = os.environ["F23_OUT"]
fl = pd.concat([pd.read_csv(F23 + "final_sumvo_gain.csv").assign(direction="gain"), pd.read_csv(F23 + "final_sumvo_loss.csv").assign(direction="loss")]).set_index("bed_idx")
out = []
for b in fl.index:
    L, wm = LP.load_example_data(F23, "sum", int(b), int(fl.loc[b].w_start), int(fl.loc[b].w_end))
    ok = np.isfinite(L) & np.isfinite(wm); L = np.round(L[ok]); y = wm[ok]
    lv, inv = np.unique(L, return_inverse=True); n = np.bincount(inv); m = np.bincount(inv, weights=y) / n
    sd = np.sqrt(np.bincount(inv, weights=(y - m[inv]) ** 2) / np.maximum(n - 1, 1))
    k = n >= MINN
    lev = [[float(x), round(float(mu), 4), round(float(sd_), 4), int(c)] for x, mu, sd_, c in zip(lv[k], m[k], sd[k], n[k])]
    if len(lev) < 4: continue
    d = meta(b); d.update(direction=fl.loc[b].direction, levels=lev)
    out.append(d)
json.dump(dict(rule="mean window methylation by summed repeat length; length groups of at least 20 persons; loci with at least 4 groups", n_loci=len(out), loci=out), open(os.path.join(OUT, "fig2_curves.json"), "w"), separators=(",", ":"))
print("fig3", len(rows), "fig2", len(out))
