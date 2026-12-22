#!/usr/bin/env python3
"""Fig 3 stage 31c: flag loci where TRGT and the reads disagree about the far allele (decided 2026-12-22).
For every person-locus with exactly one TRGT allele at or above the Fig 1 cut (stage 31b), the far allele is supported when a haplotype with at least 2 spanning reads either matches it in stage 31 (match > 0, trgt_len at the far length) or has a read median at or above the cut. It is contradicted when both haplotypes have at least 2 reads and neither is supported. A locus is flagged when at least F3_FLAG_MINN person-loci are evaluable (supported or contradicted) and at least F3_FLAG_FRAC (0.5) of them are contradicted.
Env: F3_OUT (needs alleles/, f1cut_per_locus.csv), F3_UNIV, F3_PERS, F3_WORKERS, F3_FLAG_MINN (5), F3_FLAG_FRAC (0.5). Out: F3_OUT/trgt_read_flag.csv (bed_idx, n_eval, n_contra, frac, flagged)."""
import os, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
E = os.environ; OUT = E["F3_OUT"]; U = E["F3_UNIV"]
cut = pd.read_csv(OUT + "f1cut_per_locus.csv").set_index("bed_idx").cut_bp; B = cut.index.values.astype(int); C = cut.values.astype(float)
pt = pd.read_csv(E["F3_PERS"]); a1 = np.load(U + "/a1.npy", mmap_mode="r"); a2 = np.load(U + "/a2.npy", mmap_mode="r")
def one(i):
    p, col = int(pt.person.values[i]), int(pt.col.values[i]); x = np.asarray(a1[B, col], float); y = np.asarray(a2[B, col], float)
    far = ((x >= C) ^ (y >= C)); fb = B[far]; fv = np.where(x >= C, x, y)[far]; fc = C[far]
    if len(fb) == 0: return None
    f = os.path.join(OUT, "alleles", "%d.tsv.gz" % p)
    if not os.path.exists(f): return None
    d = pd.read_csv(f, sep="\t", usecols=["bed_idx", "hp", "n_reads", "len_bp", "len_read", "trgt_len", "match"]); d = d[d.bed_idx.isin(fb) & (d.n_reads >= 2)]
    d["cut"] = d.bed_idx.map(dict(zip(fb, fc))); d["far"] = d.bed_idx.map(dict(zip(fb, fv)))
    d["sup"] = ((d.match > 0) & ((d.trgt_len - d.far).abs() <= 1)) | (d.len_read >= d.cut)
    g = d.groupby("bed_idx").agg(nh=("hp", "size"), sup=("sup", "any")); g = g[g.nh >= 2]
    return pd.DataFrame({"bed_idx": g.index.values, "contra": (~g.sup).values.astype(int)})
if __name__ == "__main__":
    with ProcessPoolExecutor(int(E.get("F3_WORKERS", 8))) as ex: parts = [r for r in ex.map(one, range(len(pt)), chunksize=50) if r is not None]
    t = pd.concat(parts).groupby("bed_idx").contra.agg(n_eval="size", n_contra="sum").reset_index(); t["frac"] = t.n_contra / t.n_eval
    t["flagged"] = (t.n_eval >= int(E.get("F3_FLAG_MINN", 5))) & (t.frac >= float(E.get("F3_FLAG_FRAC", 0.5)))
    t.to_csv(OUT + "trgt_read_flag.csv", index=False); print("loci evaluated", len(t), "flagged", int(t.flagged.sum()), flush=True); print("STAGE31C DONE", flush=True)
