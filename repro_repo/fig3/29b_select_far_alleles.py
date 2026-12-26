#!/usr/bin/env python3
"""Fig 3 stage 29b: widen the stage 29 selection so every person-locus whose TRGT allele reaches the Fig 1 allele-level cut is read (plus the stage 29 selection, which includes the reference persons).
Env: F3_UNIV, F3_PERS (persons_analysis.csv with col), F3_CUTCSV (31b f1cut_per_locus.csv: bed_idx, cut_bp), F3_SEL_IN (stage 29 select.csv), F3_OUT. Out: F3_OUT/select.csv, select_summary.txt."""
import os, numpy as np, pandas as pd
E = os.environ; U = E["F3_UNIV"]; OUT = E["F3_OUT"]; os.makedirs(OUT, exist_ok=True)
pt = pd.read_csv(E["F3_PERS"]); cut = pd.read_csv(E["F3_CUTCSV"]).set_index("bed_idx").cut_bp
a1 = np.load(os.path.join(U, "a1.npy"), mmap_mode="r"); a2 = np.load(os.path.join(U, "a2.npy"), mmap_mode="r")
cols = pt.col.values.astype(int); P = pt.person.values.astype(int); rows = []
for b, c in cut.items():
    x = np.maximum(np.asarray(a1[int(b), cols]), np.asarray(a2[int(b), cols])); k = np.where(x >= c)[0]
    rows.append(pd.DataFrame({"person": P[k], "bed_idx": int(b)}))
new = pd.concat(rows); old = pd.read_csv(E["F3_SEL_IN"])
sel = pd.concat([old[["person", "bed_idx"]], new]).drop_duplicates()
sel.to_csv(os.path.join(OUT, "select.csv"), index=False)
open(os.path.join(OUT, "select_summary.txt"), "w").write("old %d far-allele %d union %d\n" % (len(old), len(new), len(sel)))
print(open(os.path.join(OUT, "select_summary.txt")).read())
