"""Stage 42: person x locus exposure matrices from the per-locus dynamic calls (stage 41).
Same layout as stage 34: longest counting allele length (bp) per person, 0 for other persons, NaN rows for loci not called in that direction.
Output: F23_OUT/len_dyngain.npy, len_dynloss.npy (inputs of fig23/12b with F23_EXPO=dyngain|dynloss). Env: F3_OUT, F23_OUT."""
import os, numpy as np, pandas as pd
O = os.environ["F3_OUT"]; F = os.environ["F23_OUT"]
mp = pd.read_csv(F + "/locus_packed_map.csv"); pers = pd.read_csv(F + "/persons_analysis.csv")
row = {int(b): i for i, b in enumerate(mp.bed_idx)}; col = {int(p): j for j, p in enumerate(pers.person)}
calls = pd.read_csv(O + "/dyn/calls_dyn.csv"); al = pd.read_csv(O + "/dyn/dyn_alleles_INTERNAL.csv")
for d in ("gain", "loss"):
    M = np.full((len(mp), len(pers)), np.nan, dtype="float32")
    loci = [int(b) for b in calls.loc[calls["dyn_call_" + d], "bed_idx"] if int(b) in row]
    for b in loci: M[row[b], :] = 0
    c = al[(al["dyn_" + d]) & al.bed_idx.isin(loci)]
    g = c.groupby(["bed_idx", "person"]).len_bp.max().reset_index()
    for b, p, l in zip(g.bed_idx, g.person, g.len_bp):
        if int(p) in col: M[row[int(b)], col[int(p)]] = l
    np.save(F + "/len_dyn%s.npy" % d, M); print(d, len(loci), "loci;", len(g), "person-locus carriers")
