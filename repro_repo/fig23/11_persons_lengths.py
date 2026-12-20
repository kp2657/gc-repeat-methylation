#!/usr/bin/env python3
"""Fig 2/3 stage 11: analysis person table and allele-length matrices for the 8,858 autosomal variable-or-outlier loci.
Persons = universe persons (a1/a2 columns) that are numeric AoU ids AND have a methylation fetch (packed) AND a covariate row. Allele lengths: TRGT arrays a1/a2 only (bp), converted to repeat units (bp / canonical motif length), 0/negative = missing.
Inputs (env): F23_UNIV (universe_ml2_inputs dir), F23_COV (person_covariates.csv), F23_MAP (stage-10 locus_packed_map.csv), F23_PACK_NEW2 (any packed dir holding the 11,788 methylation persons), F23_OUT.
Out: persons_analysis.csv (person, col, age, male, anc), len_long.npy, len_short.npy (float32 loci x persons, repeat units, NaN missing; rows = locus_packed_map order), len_sum.npy."""
import os, numpy as np, pandas as pd
E = os.environ; U = E["F23_UNIV"]; OUT = E["F23_OUT"]; os.makedirs(OUT, exist_ok=True)
pers = [l.strip() for l in open(os.path.join(U, "persons.txt"))]
cov = pd.read_csv(E["F23_COV"]); cm = cov.set_index("person")
meth = set(int(f.split(".")[0]) for f in os.listdir(E["F23_PACK_NEW2"]) if f.endswith(".npy") and ".off." not in f)
col = [i for i, p in enumerate(pers) if p.isdigit() and int(p) in meth and int(p) in cm.index]
pt = pd.DataFrame({"person": [int(pers[i]) for i in col], "col": col})
pt["age"] = cm.loc[pt.person, "age"].values; pt["male"] = cm.loc[pt.person, "male"].values; pt["anc"] = cm.loc[pt.person, "anc"].values
pt.to_csv(os.path.join(OUT, "persons_analysis.csv"), index=False)
print("persons", len(pt), pt.anc.value_counts().to_dict(), flush=True)
mp = pd.read_csv(E["F23_MAP"]); lt = pd.read_csv(os.path.join(U, "locus_table_ml2.tsv"), sep="\t")
bi = mp.bed_idx.values.astype(int); mlen = lt.CanonicalMotif.str.len().values[bi].astype(np.float32)
a1 = np.load(os.path.join(U, "a1.npy"), mmap_mode="r"); a2 = np.load(os.path.join(U, "a2.npy"), mmap_mode="r")
cols = np.array(col)
L = np.full((len(bi), len(cols)), np.nan, np.float32); S = L.copy()
for k0 in range(0, len(bi), 500):
    ii = bi[k0:k0 + 500]
    x1 = np.asarray(a1[ii][:, cols], dtype=np.float32); x2 = np.asarray(a2[ii][:, cols], dtype=np.float32)
    x1[x1 <= 0] = np.nan; x2[x2 <= 0] = np.nan
    m = mlen[k0:k0 + 500, None]; x1 = x1 / m; x2 = x2 / m
    L[k0:k0 + 500] = np.fmax(x1, x2); S[k0:k0 + 500] = np.fmin(x1, x2)
np.save(os.path.join(OUT, "len_long.npy"), L); np.save(os.path.join(OUT, "len_short.npy"), S); np.save(os.path.join(OUT, "len_sum.npy"), L + S)
ok = np.isfinite(L) & np.isfinite(S)
print("loci", len(bi), "genotype call rate median", float(np.median(ok.mean(1))), "loci with <50 persons called", int((ok.sum(1) < 50).sum()))
