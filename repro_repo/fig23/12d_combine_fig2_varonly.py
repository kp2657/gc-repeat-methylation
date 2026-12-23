#!/usr/bin/env python3
"""Stage 12d: combine 12b (discovery window, permutation p, eta2) and 12c (per-ancestry slopes) into the Fig 2 locus table.
Rules (interview decisions): discovery = BH q<0.05 on adaptive permutation p over all assessable loci;
testable ancestry = n>=NMIN persons with a window mean and finite se>0; replication = inverse-variance meta over testable ancestries
BH q<0.05 (jointly over loci with >=1 testable ancestry) AND same sign as discovery in EVERY testable ancestry;
zero testable ancestries -> not assessable for replication. eta2 cutoff is NOT fixed: table of discovery/replication counts across eta2 thresholds.
Env: F23_OUT, F23_EXPO. Writes F23_OUT/fig2_<expo>/locus_table.csv, eta2_curve.csv, summary.json (all aggregate; locus-level only)."""
import os, glob, json, numpy as np, pandas as pd
from scipy import stats
OUT = os.environ["F23_OUT"]; EXPO = os.environ.get("F23_EXPO", "sum"); NMIN = 6
OD = OUT + "fig2_" + EXPO + "_varonly/"; os.makedirs(OD, exist_ok=True)
def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n); r = p[o] * n / (np.arange(n) + 1)
    q[o] = np.minimum.accumulate(r[::-1])[::-1]; return np.minimum(q, 1)
S = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(OUT + "scan_" + EXPO + "/*.csv")) if os.path.getsize(f) > 2], ignore_index=True)
A = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(OUT + "scan_" + EXPO + "_anc/*.csv")) if os.path.getsize(f) > 2], ignore_index=True)
mp_ = pd.read_csv(OUT + "locus_packed_map.csv"); S = S[S.bed_idx.isin(mp_.loc[mp_.variable.astype(bool), "bed_idx"])].reset_index(drop=True)
D = S.merge(A, on="bed_idx", how="left"); anc = [c[5:] for c in A.columns if c.startswith("beta_")]
ok = D.status == "ok"; D["q_disc"] = np.nan; D.loc[ok, "q_disc"] = bh(D.loc[ok, "p"].values)
D["discovery"] = D.q_disc < 0.05
T = np.column_stack([(D["n_" + u].fillna(0) >= NMIN) & D["se_" + u].notna() & (D["se_" + u] > 0) for u in anc]); D["n_testable"] = T.sum(1)
B = np.column_stack([D["beta_" + u] for u in anc]); SE = np.column_stack([D["se_" + u] for u in anc])
W = np.where(T, 1 / np.where(SE > 0, SE, np.nan) ** 2, 0); Bz = np.where(T, B, 0)
with np.errstate(all="ignore"):
    D["meta_beta"] = (W * Bz).sum(1) / W.sum(1); D["meta_se"] = 1 / np.sqrt(W.sum(1))
D["meta_z"] = D.meta_beta / D.meta_se; D["meta_p"] = 2 * stats.norm.sf(np.abs(D.meta_z))
asses = ok & (D.n_testable >= 1); D["q_meta"] = np.nan; D.loc[asses, "q_meta"] = bh(D.loc[asses, "meta_p"].values)
sg = np.sign(D["sign"].values)[:, None]; same = np.where(T, np.sign(B) == sg, True).all(1)
D["same_sign_all"] = same; D["replicated"] = asses & (D.q_meta < 0.05) & same & D.discovery
D["rep_assessable"] = asses
D.to_csv(OD + "locus_table.csv", index=False)
rows = []
for t in [0, 0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.10, 0.15, 0.20]:
    m = D.discovery & (D.eta2 >= t); a = m & D.rep_assessable
    rows.append(dict(eta2_min=t, discovery=int(m.sum()), rep_assessable=int(a.sum()), replicated=int((m & D.replicated).sum()),
                     frac_replicated=float((m & D.replicated).sum() / a.sum()) if a.sum() else np.nan))
pd.DataFrame(rows).to_csv(OD + "eta2_curve.csv", index=False)
sm = dict(loci=len(D), status=D.status.value_counts().to_dict(), discovery=int(D.discovery.sum()), rep_assessable_among_disc=int((D.discovery & D.rep_assessable).sum()),
          replicated=int(D.replicated.sum()), n_testable_hist=D.n_testable.value_counts().sort_index().to_dict())
json.dump(sm, open(OD + "summary.json", "w"), default=int, indent=1); print(sm); print(pd.DataFrame(rows).round(3).to_string())
