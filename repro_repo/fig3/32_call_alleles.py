#!/usr/bin/env python3
"""Fig 3 stage 32: frozen band-rule allele caller (rule frozen 2026-12-12, applied to read-resolved haplotypes).
Per locus (one shared-rule window, stage 31): L90 = 90th percentile of all TRGT allele lengths (bp, analysis persons). Common haplotypes = both haplotypes of persons whose longest TRGT allele <= L90 (no length-haplotype pairing needed). Band = p5..p95 of window methylation (nmod/cov, cov>=MINCOV) of common haplotypes, w = p95-p5.
Candidate alleles = read-resolved haplotypes (stage 30/31: >=2 spanning reads, window cov>=MINCOV) with median read length > L90. Gain if methylation > p95+w; loss if < p5-w. A locus is CALLED when >=3 candidate alleles count (gain and loss separate).
Env: F3_OUT, F3_MAP, F3_WIN, F3_UNIV, F3_PERS, F3_MINCOV (20), F3_MINREADS (2), F3_CUT (optional: f1cut_per_locus.csv, candidates must also be >= the locus Fig 1 cut). Out: F3_OUT/calls.csv (aggregate), F3_OUT/cand_alleles_INTERNAL.csv (person-level, internal), F3_OUT/common_cloud_INTERNAL.csv (read-resolved common haplotypes)."""
import os, glob, numpy as np, pandas as pd
E = os.environ; OUT = E["F3_OUT"]; MINCOV = int(E.get("F3_MINCOV", 20)); U = E["F3_UNIV"]
win = pd.read_csv(E["F3_WIN"]); mp = pd.read_csv(E["F3_MAP"]); mp = mp[mp.outlier & mp.bed_idx.isin(win.bed_idx)]
B = np.sort(mp.bed_idx.values.astype(int)); b2l = {b: i for i, b in enumerate(B)}
pt = pd.read_csv(E["F3_PERS"]); p2i = {int(p): i for i, p in enumerate(pt.person.values)}; cols = pt.col.values.astype(int)
a1 = np.load(os.path.join(U, "a1.npy"), mmap_mode="r"); a2 = np.load(os.path.join(U, "a2.npy"), mmap_mode="r")
x1 = np.asarray(a1[B][:, cols], dtype=np.float32); x2 = np.asarray(a2[B][:, cols], dtype=np.float32); x1[x1 < 0] = np.nan; x2[x2 < 0] = np.nan
L90 = np.nanpercentile(np.concatenate([x1, x2], axis=1), 90, axis=1); mx = np.fmax(x1, x2); COMMON = np.nan_to_num(mx, nan=1e9) <= L90[:, None]
fs = sorted(glob.glob(OUT + "/alleles/*.tsv.gz")); parts = []
for f in fs:
    d = pd.read_csv(f, sep="\t", usecols=["person", "bed_idx", "hp", "n_reads", "len_bp", "cov", "nmod"]); parts.append(d)
D = pd.concat(parts, ignore_index=True); D = D[D.bed_idx.isin(B)]
D["l"] = D.bed_idx.map(b2l).astype(int); D["i"] = D.person.astype(int).map(p2i)
D = D[D.i.notna()]; D["i"] = D.i.astype(int)
D = D[D["cov"].fillna(0) >= MINCOV]; D["m"] = D.nmod / D["cov"]
D["common_person"] = COMMON[D.l.values, D.i.values]
c = D[D.common_person]
q = c.groupby("l").m.quantile([0.05, 0.95]).unstack(); q.columns = ["p5", "p95"]; q["n_common_haps"] = c.groupby("l").size()
q["w"] = q.p95 - q.p5; q["L90"] = L90[q.index.values]
cand = D[D.len_bp.notna() & (D.n_reads >= int(E.get("F3_MINREADS", 2)))].copy(); cand = cand.join(q[["p5", "p95", "w", "L90"]], on="l"); cand = cand[cand.len_bp > cand.L90]
if E.get("F3_EXCLUDE"):  # loci where TRGT and reads disagree (stage 31c)
    _fl = pd.read_csv(E["F3_EXCLUDE"]); cand = cand[~cand.bed_idx.isin(_fl[_fl.flagged].bed_idx)].copy()
if E.get("F3_CUT"):  # Fig 1 cut for outlier alleles (stage 31b), decided 2026-12-21
    _cut = pd.read_csv(E["F3_CUT"]).set_index("bed_idx").cut_bp
    cand = cand[cand.len_bp >= cand.bed_idx.map(_cut).fillna(np.inf)].copy()
cand["gain"] = cand.m > cand.p95 + cand.w; cand["loss"] = cand.m < cand.p5 - cand.w
agg = cand.groupby("l").agg(n_cand=("m", "size"), n_gain=("gain", "sum"), n_loss=("loss", "sum"))
res = q.join(agg, how="left").fillna({"n_cand": 0, "n_gain": 0, "n_loss": 0}); res["bed_idx"] = B[res.index.values]
res["call_gain"] = res.n_gain >= 3; res["call_loss"] = res.n_loss >= 3; res["gain_feasible"] = (res.p95 + res.w) <= 1; res["loss_feasible"] = (res.p5 - res.w) >= 0
res.reset_index(drop=True).to_csv(OUT + "/calls.csv", index=False)
cand.to_csv(OUT + "/cand_alleles_INTERNAL.csv", index=False)
cl = D[D.len_bp.notna() & (D.len_bp <= D.l.map(lambda k: L90[k]))]; cl.to_csv(OUT + "/common_cloud_INTERNAL.csv", index=False)
print("loci", len(B), "with band", len(q), "called gain", int(res.call_gain.sum()), "loss", int(res.call_loss.sum()), "gain infeasible", int((~res.gain_feasible).sum()), flush=True)
