#!/usr/bin/env python3
"""94: size the undercalling check. Per outlier-tested NON-hit locus: carriers of outlier (expanded) alleles (same threshold rule as script 21),
non-carrier pool, and ancestry x sex x age-decade matched controls (1:1 and 1:3). Also the union of persons to fetch.
Internal outputs (person-level) stay on the Workbench."""
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)) + "/"; sys.path.insert(0, HERE)
from config import IN, OUT, THRESH
import numpy as np, pandas as pd
P = IN + "trgt_parsed/"; O = OUT + "cpg_pilot/"
pers = [int(l.strip()) for l in open(os.path.expanduser("~") + "/trgt_parsed/persons.txt")]
cov = pd.read_csv(OUT + "fig1/person_covariates.csv"); assert list(cov.person) == pers
Lg = np.load(P + "long_len_loci_major.npy", mmap_mode="r"); Sh = np.load(P + "short_len_loci_major.npy", mmap_mode="r")
bed = [l.rstrip().split(chr(9)) for l in open(IN + "trgt_v2/adv12034.trgt.bed")]
mlen = np.array([len(b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0]) for b in bed])
el = pd.read_csv(OUT + "fig1/outlier_methylation_eligibility.csv"); el = el[el.k_meth >= 5]
hits = set(pd.read_csv(OUT + "fig1/loci123.csv").query("cls == 'outlier_hit'").idx)
el = el[~el.idx.isin(hits)].reset_index(drop=True)
print("eligible outlier-tested", len(el) + len(hits & set(pd.read_csv(OUT + "fig1/outlier_methylation_eligibility.csv").query("k_meth >= 5").idx)), "| non-hit", len(el), "| excluded hits", len(hits))
strata = (cov.anc.astype(str) + "|" + cov.male.astype(str) + "|" + (cov.age // 10).astype(str)).values
ok = np.isfinite(cov.age.values.astype(float)) & np.isfinite(cov.male.values.astype(float))
rng = np.random.default_rng(5); rows = []; carrier_union = set(); ctrl_union11 = set(); ctrl_union13 = set()
for j, rr, gr in zip(el.idx.values, el.ratio_rule.values, el.gap_rule.values):
    Lb = np.asarray(Lg[j], float); Sb = np.asarray(Sh[j], float)
    allb = np.concatenate([Lb, Sb]); allb = allb[np.isfinite(allb) & (allb > 0)]
    if len(allb) < 20: continue
    p90 = np.percentile(allb, 90); med = np.median(allb); u = np.unique(allb[allb > med]); thr = np.inf
    if rr: thr = min(thr, THRESH * p90)
    if gr and len(u) >= 2:
        v = np.concatenate([[med], u]); i = int(np.diff(v).argmax()); thr = min(thr, u[i])
    if not np.isfinite(thr): continue
    big = np.nan_to_num(Lb, nan=0) >= thr; big |= np.nan_to_num(Sb, nan=0) >= thr
    have = (np.isfinite(Lb) & (Lb > 0)) | (np.isfinite(Sb) & (Sb > 0))
    car = np.where(big & ok)[0]; pool = np.where(~big & have & ok)[0]
    m1 = []; m3 = []
    for s in np.unique(strata[car]):
        c = car[strata[car] == s]; pp = pool[strata[pool] == s]
        if len(pp) == 0: continue
        pick = rng.permutation(pp)
        m1 += list(pick[:len(c)]); m3 += list(pick[:3 * len(c)])
    carrier_union |= set(car.tolist()); ctrl_union11 |= set(m1); ctrl_union13 |= set(m3)
    rows.append((j, len(car), len(pool), len(m1), len(m3)))
R = pd.DataFrame(rows, columns=["idx", "n_carriers", "n_pool", "n_ctrl_1to1", "n_ctrl_1to3"])
R.to_csv(O + "undercall_carrier_counts_INTERNAL.csv", index=False)
print("loci with a defined outlier threshold:", len(R))
q = R.n_carriers.quantile([0, .1, .25, .5, .75, .9, 1]).round(0).to_dict(); print("carriers per locus quantiles:", q)
for k in (5, 10, 20, 50): print("loci with >=%d carrier persons: %d" % (k, int((R.n_carriers >= k).sum())))
print("loci with matched 1:1 controls filling all carriers:", int((R.n_ctrl_1to1 >= R.n_carriers).sum()))
car = sorted(carrier_union); allp = {1: sorted(carrier_union | ctrl_union11), 3: sorted(carrier_union | ctrl_union13)}
print("UNION persons: carriers", len(car), "| carriers+1:1 controls", len(allp[1]), "| carriers+1:3 controls", len(allp[3]), "of", len(pers))
pd.DataFrame({"person": [pers[i] for i in allp[1]]}).to_csv(O + "undercall_persons_1to1_INTERNAL.csv", index=False)
pilot = set(pd.read_csv(O + "persons.csv").person); print("already fetched in pilot (in 1:1 union):", len(pilot & set(pers[i] for i in allp[1])))
