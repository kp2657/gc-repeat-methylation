#!/usr/bin/env python3
"""Stage 11b: genetic PCs (16 pca_features from AoU ancestry_preds.tsv) aligned to persons_analysis.csv.
Env: F23_PERS, F23_ANC (ancestry_preds.tsv copy), F23_OUT. Writes F23_OUT/pcs.npy (persons x 16 float32)."""
import os, ast, numpy as np, pandas as pd
P = pd.read_csv(os.environ["F23_PERS"]); OUT = os.environ["F23_OUT"]
d = {}
for line in open(os.environ["F23_ANC"]):
    f = line.rstrip("\n").split("\t")
    if f[0] == "research_id": continue
    d[int(f[0])] = np.array(ast.literal_eval(f[3]), dtype="float32")
pcs = np.full((len(P), 16), np.nan, dtype="float32")
for i, p in enumerate(P["person"].astype(int)):
    if p in d: pcs[i] = d[p][:16]
print("persons", len(P), "with PCs", int(np.isfinite(pcs[:, 0]).sum()))
np.save(OUT + "pcs.npy", pcs)
