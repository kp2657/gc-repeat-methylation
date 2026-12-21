# 03g: Fig 1 feature enrichment against the SCREENED set, for two independent sets:
#   variable vs screened-not-variable,  outlier (all outliers) vs screened-not-outlier.
# Reuses the 03f setup (first 20 lines: inputs, merge, features) so the universe is identical.
# Writes OUT/fig1/tables/TableS7b_feature_ORs_vs_screened.csv and prints a summary.
import os, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
src = open(HERE + "03f_fig1_new_universe.py").read().split(chr(10))
exec(chr(10).join(src[:20]))
from scipy.stats import fisher_exact
vm = fl.variable.values.astype(bool)
om = u["outlier"].values.astype(bool)           # all outliers, independent of variable
N = len(m)
isl_ = np.asarray(islF, bool); tss_ = np.asarray(tssF, bool); utr_ = np.asarray(utrF, bool)
isl0 = (dd["island"].values == 0)
cpgm = np.array(["CG" in (s_ + s_) for s_ in m.CanonicalMotif.fillna("").values])
feats = {
    "Promoter + island": isl_ & tss_,
    "CpG island within 1 kb": isl_,
    "TSS within 1 kb": tss_,
    "5' UTR within 1 kb": utr_,
    "CpG island intersecting": isl0,
    "CpG island within 1 kb, not intersecting": isl_ & ~isl0,
    "CpG in repeat motif": cpgm,
}
for k, v in F.items():
    if len(v) == N and k not in feats: feats[k] = np.asarray(v, bool)
rows = []
for gname, g in [("variable", vm), ("outlier", om)]:
    for k, x in feats.items():
        a = int((x & g).sum()); b = int(g.sum()) - a
        c = int((x & ~g).sum()); d = int((~g).sum()) - c
        if min(a, b, c, d) == 0:
            orr = p = lo = hi = np.nan
        else:
            orr, p = fisher_exact([[a, b], [c, d]]); se = np.sqrt(1/a + 1/b + 1/c + 1/d)
            lo, hi = orr * np.exp(-1.96 * se), orr * np.exp(1.96 * se)
        rows.append(dict(set=gname, feature=k, OR=orr, lo=lo, hi=hi, p_fisher=p,
                         n_set_with=a, n_set=int(g.sum()), n_rest_with=c, n_rest=int((~g).sum())))
T = pd.DataFrame(rows)
od = os.environ.get("FIG1_ORS_OUT", C + "fig1/tables/"); os.makedirs(od, exist_ok=True)
T.to_csv(od + "TableS7b_feature_ORs_vs_screened.csv", index=False)
print("screened", N, "variable", int(vm.sum()), "outlier", int(om.sum()), "both", int((vm & om).sum()))
print(T[["set", "feature", "OR", "lo", "hi", "n_set_with"]].round(2).to_string())
