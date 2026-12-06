
# 102: person-level outlier carrier vs non-carrier flank methylation (no haplotype ordering needed).
# y = (m1+m2)/(c1+c2) over the Fig 1 flank ROI arrays; carrier = TRGT allele >= outlier threshold (script 19 logic);
# OLS y ~ carrier + age + male + ancestry, HC1 robust t. Compares with script 19 allele-level beta (outlier_methylation_test.csv).
import os, sys, time, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import IN, OUT, THRESH
H = os.path.expanduser("~"); P = H + "/trgt_parsed/"; A = H + "/cohort_v2/arrays/"; AR = H + "/cohort_v2/arrays_roi/"
MINC = 5
pers = [int(l.strip()) for l in open(P + "persons.txt")]; spers = [l.strip() for l in open(A + "persons.txt")]; si = {p: i for i, p in enumerate(spers)}
sel = np.array([si[str(p)] for p in pers]); npers = len(pers)
cov = pd.read_csv(OUT + "fig1/person_covariates.csv"); assert list(cov.person) == pers
age = cov.age.values.astype(float); age = (age - np.nanmean(age)) / np.nanstd(age); male = cov.male.values.astype(float)
D = pd.get_dummies(cov.anc.astype(str), drop_first=True).values.astype(float); Xp = np.column_stack([age, male, D]); okp = np.isfinite(Xp).all(1)
ld = lambda f: np.load(f, mmap_mode="r")[sel]
m1 = ld(AR + "fm1.npy"); m2 = ld(AR + "fm2.npy"); c1 = ld(AR + "fc1.npy"); c2 = ld(AR + "fc2.npy")
Lg = np.load(P + "long_len_loci_major.npy", mmap_mode="r"); Sh = np.load(P + "short_len_loci_major.npy", mmap_mode="r")
el = pd.read_csv(OUT + "fig1/outlier_methylation_eligibility.csv"); el = el[el.k_meth >= 5]
R19 = pd.read_csv(OUT + "fig1/outlier_methylation_test.csv").set_index("idx")
hits = pd.read_csv(OUT + "fig1/loci123.csv"); oh = set(hits[hits.cls == "outlier_hit"].idx)
rows = []
for j, rr, gr in zip(el.idx.values, el.ratio_rule.values, el.gap_rule.values):
    Lb = np.asarray(Lg[j], float); Sb = np.asarray(Sh[j], float); allb = np.concatenate([Lb, Sb]); allb = allb[np.isfinite(allb) & (allb > 0)]
    p90 = np.percentile(allb, 90); med = np.median(allb); u = np.unique(allb[allb > med]); thr = np.inf
    if rr: thr = min(thr, THRESH * p90)
    if gr and len(u) >= 2:
        v = np.concatenate([[med], u]); i = int(np.diff(v).argmax()); thr = min(thr, u[i])
    car = (np.nan_to_num(Lb, nan=0) >= thr) | (np.nan_to_num(Sb, nan=0) >= thr)
    c = np.asarray(c1[:, j], float) + np.asarray(c2[:, j], float); mm = np.asarray(m1[:, j], float) + np.asarray(m2[:, j], float)
    ok = okp & np.isfinite(c) & np.isfinite(mm) & (c >= 2 * MINC) & (np.isfinite(Lb) | np.isfinite(Sb))
    if car[ok].sum() < 5 or (~car[ok]).sum() < 5: continue
    y = (mm / np.where(c > 0, c, np.nan))[ok]; X = np.column_stack([np.ones(ok.sum()), car[ok].astype(float), Xp[ok]]); X = X[:, np.r_[True, True, X[:, 2:].std(0) > 0]]
    XtXi = np.linalg.pinv(X.T @ X); b = XtXi @ (X.T @ y); e = y - X @ b; K = X.shape[1]; n = len(y)
    V = XtXi @ (X.T * (e ** 2)) @ X @ XtXi * n / (n - K); se = np.sqrt(V[1, 1]); t = b[1] / se
    r19 = R19.loc[j] if j in R19.index else None
    rows.append((j, int(j in oh), int(car[ok].sum()), int(ok.sum()), b[1], se, t, 2 * stats.t.sf(abs(t), n - K),
                 np.nan if r19 is None else r19.beta, np.nan if r19 is None else r19.t, np.nan if r19 is None else r19.q))
R = pd.DataFrame(rows, columns=["idx", "hit32", "n_carrier_persons", "n_persons", "beta_person", "se_person", "t_person", "p_person", "beta19_allele", "t19", "q19"])
R.to_csv(OUT + "fig1/outlier_person_level_check_INTERNAL.csv", index=False)
print("loci", len(R), "hits", int(R.hit32.sum()))
