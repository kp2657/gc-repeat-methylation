#!/usr/bin/env python3
"""97: fast subset for the undercalling check: NL random non-hit loci with >=10 carriers; per locus up to CAP carriers + CAP matched controls, greedy reuse.
Writes outputs/undercall/loci_fast.csv, persons_fast.csv and re-orders persons.csv (fast persons first) so 96_undercall_fetch.py can continue to the full set."""
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)) + "/"; sys.path.insert(0, HERE)
from config import IN, OUT, THRESH
import numpy as np, pandas as pd
NL = int(sys.argv[1]); CAP = int(sys.argv[2]); P = IN + "trgt_parsed/"; O = OUT + "undercall/"
pers = [int(l.strip()) for l in open(os.path.expanduser("~") + "/trgt_parsed/persons.txt")]
cov = pd.read_csv(OUT + "fig1/person_covariates.csv"); assert list(cov.person) == pers
Lg = np.load(P + "long_len_loci_major.npy", mmap_mode="r"); Sh = np.load(P + "short_len_loci_major.npy", mmap_mode="r")
loci = pd.read_csv(O + "loci_nonhit.csv"); el = pd.read_csv(OUT + "fig1/outlier_methylation_eligibility.csv").set_index("idx")
strata = (cov.anc.astype(str) + "|" + cov.male.astype(str) + "|" + (cov.age // 10).astype(str)).values
ok = np.isfinite(cov.age.values.astype(float)) & np.isfinite(cov.male.values.astype(float))
pilot = set(pd.read_csv(OUT + "cpg_pilot/persons.csv").person); done = {int(f.split(".")[0]) for f in os.listdir(O + "raw")}
cand = []
for j in loci.idx.values:
    rr, gr = el.loc[j, "ratio_rule"], el.loc[j, "gap_rule"]
    Lb = np.asarray(Lg[j], float); Sb = np.asarray(Sh[j], float); allb = np.concatenate([Lb, Sb]); allb = allb[np.isfinite(allb) & (allb > 0)]
    p90 = np.percentile(allb, 90); med = np.median(allb); u = np.unique(allb[allb > med]); thr = np.inf
    if rr: thr = min(thr, THRESH * p90)
    if gr and len(u) >= 2: v = np.concatenate([[med], u]); i = int(np.diff(v).argmax()); thr = min(thr, u[i])
    big = (np.nan_to_num(Lb, nan=0) >= thr) | (np.nan_to_num(Sb, nan=0) >= thr); have = (np.nan_to_num(Lb, nan=0) > 0) | (np.nan_to_num(Sb, nan=0) > 0)
    car = np.where(big & ok)[0]
    if len(car) >= 10: cand.append((j, car, np.where(~big & have & ok)[0]))
rng = np.random.default_rng(8); pick_l = [cand[i] for i in rng.permutation(len(cand))[:NL]]
sel = {i for i, p in enumerate(pers) if p in done}; rows = []
for j, car, pool in sorted(pick_l, key=lambda t: len(t[1])):
    cs = [c for c in car if c in sel]; rest = [c for c in rng.permutation(car) if c not in sel]; pick = (cs + rest)[:CAP]; ctrl = []
    for s in np.unique(strata[pick]):
        need = int(np.sum(strata[pick] == s)); pp = pool[strata[pool] == s]
        ctrl += ([c for c in pp if c in sel] + [c for c in rng.permutation(pp) if c not in sel])[:need]
    sel |= set(pick) | set(ctrl); rows.append((j, len(car), len(pick), len(ctrl)))
pd.DataFrame(rows, columns=["idx", "n_carriers_all", "n_carriers_sel", "n_ctrl_sel"]).to_csv(O + "loci_fast.csv", index=False)
fast = [pers[i] for i in sorted(sel)]; fast_new = [p for p in fast if p not in done]
pd.DataFrame({"person": fast}).to_csv(O + "persons_fast.csv", index=False)
old = pd.read_csv(O + "persons.csv").person.tolist(); order = list(dict.fromkeys(list(done) + fast_new + old))
pd.DataFrame({"person": order}).to_csv(O + "persons.csv", index=False)
print("loci", len(rows), "| persons in fast set", len(fast), "| already fetched", len(done), "| new to fetch", len(fast_new), "| fast-set loci with full control match", int(sum(r[3] >= r[2] for r in rows)))
