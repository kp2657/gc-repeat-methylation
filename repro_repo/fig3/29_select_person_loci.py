#!/usr/bin/env python3
"""Fig 3 stage 29: choose which (person, locus) pairs need a BAM read. A pair is selected when the person's longest TRGT allele at the locus exceeds the locus 95th percentile of longest alleles over the analysis persons (candidate rare-long), plus every locus for a random reference sample of F3_NREF persons (seed 1) as a check on the selection.
Env: F3_UNIV (universe_ml2_inputs), F3_LOCI, F3_PERS (stage 11 persons_analysis.csv with col), F3_OUT, F3_PCT (95), F3_NREF (300). Out: F3_OUT/select.csv (person, bed_idx), select_summary.txt."""
import os, numpy as np, pandas as pd
E = os.environ; U = E["F3_UNIV"]; OUT = E["F3_OUT"]; pct = float(E.get("F3_PCT", 95)); nref = int(E.get("F3_NREF", 300))
loci = pd.read_csv(E["F3_LOCI"]); B = loci.bed_idx.values.astype(int); pt = pd.read_csv(E["F3_PERS"])
a1 = np.load(os.path.join(U, "a1.npy"), mmap_mode="r"); a2 = np.load(os.path.join(U, "a2.npy"), mmap_mode="r")
cols = pt.col.values.astype(int); order = np.argsort(B); Bs = B[order]
x1 = np.asarray(a1[Bs][:, cols], dtype=np.float32); x2 = np.asarray(a2[Bs][:, cols], dtype=np.float32)
x1[x1 < 0] = np.nan; x2[x2 < 0] = np.nan; mx = np.fmax(x1, x2)
T = np.nanpercentile(mx, pct, axis=1); sel = np.nan_to_num(mx, nan=-1) > T[:, None]
rng = np.random.RandomState(1); ref = rng.choice(len(pt), nref, replace=False); sel[:, ref] = True
li, pi = np.nonzero(sel)
pd.DataFrame({"person": pt.person.values[pi].astype(int), "bed_idx": Bs[li]}).sort_values(["person", "bed_idx"]).to_csv(OUT + "/select.csv", index=False)
open(OUT + "/select_summary.txt", "w").write("pairs %d of %d (%.2f%%); persons %d; loci %d; ref persons %d\n" % (sel.sum(), sel.size, 100 * sel.mean(), len(set(pi)), len(Bs), nref))
print(open(OUT + "/select_summary.txt").read())
