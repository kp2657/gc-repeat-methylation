#!/usr/bin/env python3
"""95: minimal person set for the undercalling check. Cap carriers per locus at CAP, matched 1:1 controls (ancestry x sex x age decade),
greedy reuse of already-selected persons so the union stays small. Loci with fewer than MINC carriers are dropped (untestable)."""
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)) + "/"; sys.path.insert(0, HERE)
from config import IN, OUT, THRESH
import numpy as np, pandas as pd
P = IN + "trgt_parsed/"; O = OUT + "cpg_pilot/"
pers = [int(l.strip()) for l in open(os.path.expanduser("~") + "/trgt_parsed/persons.txt")]
cov = pd.read_csv(OUT + "fig1/person_covariates.csv"); assert list(cov.person) == pers
Lg = np.load(P + "long_len_loci_major.npy", mmap_mode="r"); Sh = np.load(P + "short_len_loci_major.npy", mmap_mode="r")
el = pd.read_csv(OUT + "fig1/outlier_methylation_eligibility.csv"); el = el[el.k_meth >= 5]
hits = set(pd.read_csv(OUT + "fig1/loci123.csv").query("cls == 'outlier_hit'").idx); el = el[~el.idx.isin(hits)]
strata = (cov.anc.astype(str) + "|" + cov.male.astype(str) + "|" + (cov.age // 10).astype(str)).values
ok = np.isfinite(cov.age.values.astype(float)) & np.isfinite(cov.male.values.astype(float))
pilot = set(pd.read_csv(O + "persons.csv").person); pil_i = {i for i, p in enumerate(pers) if p in pilot}
loci = []
for j, rr, gr in zip(el.idx.values, el.ratio_rule.values, el.gap_rule.values):
    Lb = np.asarray(Lg[j], float); Sb = np.asarray(Sh[j], float); allb = np.concatenate([Lb, Sb]); allb = allb[np.isfinite(allb) & (allb > 0)]
    if len(allb) < 20: continue
    p90 = np.percentile(allb, 90); med = np.median(allb); u = np.unique(allb[allb > med]); thr = np.inf
    if rr: thr = min(thr, THRESH * p90)
    if gr and len(u) >= 2: v = np.concatenate([[med], u]); i = int(np.diff(v).argmax()); thr = min(thr, u[i])
    if not np.isfinite(thr): continue
    big = (np.nan_to_num(Lb, nan=0) >= thr) | (np.nan_to_num(Sb, nan=0) >= thr); have = (np.nan_to_num(Lb, nan=0) > 0) | (np.nan_to_num(Sb, nan=0) > 0)
    loci.append((j, np.where(big & ok)[0], np.where(~big & have & ok)[0]))
print("non-hit loci with threshold", len(loci))
for CAP, MINC in ((10, 5), (20, 10), (50, 20)):
    rng = np.random.default_rng(3); sel = set(pil_i); n_test = 0; fill = 0
    for j, car, pool in sorted(loci, key=lambda t: len(t[1])):
        if len(car) < MINC: continue
        n_test += 1
        cs = [c for c in car if c in sel]; rest = [c for c in rng.permutation(car) if c not in sel]; pick = (cs + rest)[:CAP]
        ctrl = []
        for s in np.unique(strata[pick]):
            need = int(np.sum(strata[pick] == s)); pp = pool[strata[pool] == s]
            have_s = [c for c in pp if c in sel]; new_s = [c for c in rng.permutation(pp) if c not in sel]; ctrl += (have_s + new_s)[:need]
        fill += int(len(ctrl) >= len(pick)); sel |= set(pick) | set(ctrl)
    print("CAP %d MINC %d: loci testable %d | controls fully matched at %d | persons to fetch %d (incl. %d pilot) -> new %d" % (CAP, MINC, n_test, fill, len(sel), len(pil_i), len(sel - pil_i)))
    if CAP == 20: pd.DataFrame({"person": sorted(pers[i] for i in sel - pil_i)}).to_csv(O + "undercall_persons_cap20_INTERNAL.csv", index=False)
