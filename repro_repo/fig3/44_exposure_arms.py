#!/usr/bin/env python3
"""Fig 3 stage 44: exposure matrices for the methylation scan on ALL outlier loci (no methylation-based allele selection).
Arms (len_<name>.npy, loci in locus_packed_map order x persons in persons_analysis order; NaN = not used, 0 = non-carrier):
  f3rl  read-resolved outlier-length allele, exposure = length (bp)     loci with >=3 read-resolved carriers
  f3rb  same, binary carrier (1)
  f3tl  TRGT genotype outlier allele (>= Fig 1 cut), exposure = length   loci with >=3 TRGT carriers
  f3tb  same, binary
Read arms: carrier = person with a read-resolved candidate haplotype (len >= L90 and >= Fig 1 cut; stage 32); a person with a TRGT allele >= cut but no read-resolved candidate is NaN (unresolved), not a non-carrier.
Locus set: autosomal Fig 1 outlier loci, not TRGT/read flagged, with a shared CpG window (locus_outcomes.csv).
Env: F3_OUT, F23_OUT, F3_UNIV, F3_MINCAR (3). Out: F23_OUT/len_<arm>.npy, F3_OUT/exposure_arms_loci.csv"""
import os, numpy as np, pandas as pd
E = os.environ; C = E["F3_OUT"].rstrip("/") + "/"; F = E["F23_OUT"].rstrip("/") + "/"; U = E["F3_UNIV"]; MINC = int(E.get("F3_MINCAR", 3))
mp = pd.read_csv(F + "locus_packed_map.csv"); pers = pd.read_csv(F + "persons_analysis.csv")
row = {int(b): i for i, b in enumerate(mp.bed_idx)}; pid = {int(p): j for j, p in enumerate(pers.person)}
t = pd.read_csv(C + "locus_outcomes.csv"); cut = pd.read_csv(C + "f1cut_per_locus.csv").set_index("bed_idx").cut_bp
o = t[t.fig1_outlier & t.in_pack_map & ~t.flagged & t.in_window]
B = np.array(sorted(int(b) for b in o.bed_idx)); cols = pers.col.values.astype(int)
a1 = np.load(os.path.join(U, "a1.npy"), mmap_mode="r"); a2 = np.load(os.path.join(U, "a2.npy"), mmap_mode="r")
x1 = np.asarray(a1[B][:, cols], dtype=np.float32); x2 = np.asarray(a2[B][:, cols], dtype=np.float32)
x1[x1 <= 0] = np.nan; x2[x2 <= 0] = np.nan
X = np.fmax(x1, x2); bad = np.isnan(x1) & np.isnan(x2)
far = X >= cut.loc[B].values[:, None].astype(np.float32)
ca = pd.read_csv(C + "cand_alleles_INTERNAL.csv", usecols=["person", "bed_idx", "len_bp", "common_person", "gain"])
ca = ca[ca.gain.notna() & (ca.common_person == 0)]
g = ca.groupby(["bed_idx", "person"]).len_bp.max().reset_index()
bi = {int(b): i for i, b in enumerate(B)}
RL = np.zeros(X.shape, dtype=np.float32)
for b, p, l in zip(g.bed_idx, g.person, g.len_bp):
    if int(b) in bi and int(p) in pid: RL[bi[int(b)], pid[int(p)]] = l
carr_r = RL > 0
n_tr = far.sum(1); n_rd = carr_r.sum(1)
unres = far & ~carr_r
arms = {}
Lr = np.where(carr_r, RL, 0.0).astype(np.float32); Lr[unres] = np.nan; Lr[bad] = np.nan
Lt = np.where(far, X, 0.0).astype(np.float32); Lt[bad] = np.nan
for nm, M, keep in (("f3rl", Lr, n_rd >= MINC), ("f3rb", (carr_r.astype(np.float32)), n_rd >= MINC), ("f3tl", Lt, n_tr >= MINC), ("f3tb", far.astype(np.float32), n_tr >= MINC)):
    M = M.copy()
    if nm in ("f3rb",): M[unres] = np.nan; M[bad] = np.nan
    if nm == "f3tb": M[bad] = np.nan
    full = np.full((len(mp), len(pers)), np.nan, dtype=np.float32)
    for i in np.where(keep)[0]: full[row[int(B[i])]] = M[i]
    np.save(F + "len_%s.npy" % nm, full); arms[nm] = int(keep.sum())
pd.DataFrame({"bed_idx": B, "n_trgt_carriers": n_tr, "n_read_carriers": n_rd, "n_unresolved": unres.sum(1)}).to_csv(C + "exposure_arms_loci.csv", index=False)
print("loci in set", len(B), "persons", len(pers)); print(arms)
print("median carriers read/trgt", float(np.median(n_rd[n_rd >= MINC])), float(np.median(n_tr[n_tr >= MINC])))
print("read-arm loci: median unresolved persons", float(np.median(unres.sum(1)[n_rd >= MINC])))
