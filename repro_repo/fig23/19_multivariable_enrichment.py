# SUPERSEDED rule (SuSiE + FINEMAP). Final rule = SuSiE + lead-SNP conditioning, see fig23/cond_rule.py. Not part of run_fig23_varonly_p50.sh.
"""Stage 19: multivariable model of what drives Confirmed loci (Fig 2 panel after the enrichment panels).
Outcome: Confirmed (SuSiE PIP>0.95 and FINEMAP PIP>FM) vs other testable loci. Predictors, nested to handle collinearity:
 fixed: genomic element dummies (baseline intron), CGI overlap, CGI within 1 kb (not overlapping), TSS within 1 kb,
        motif length (log2), motif CpG content (has CpG, CpGs per repeat unit), detectability (log SD of repeat length, log window CpGs);
 random-like: canonical-motif identity (ridge-penalised dummies = random effect; penalty by 5-fold CV), so identity only carries what
        length and CpG content do not. No motif is dropped or pooled.
Attribution: 5-fold CV log-loss and AUC, add-one (to detectability baseline) and drop-one (from full model) per group.
Env: F23_OUT, F23_FM (default 0.95), F23_FIG1_OUT. Outputs (INTERNAL, motif-level): F23_OUT/multivar/*.csv"""
import os, sys, warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score, log_loss
from scipy.stats import norm
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/../config")
from config_inputs import W
OUT = os.environ["F23_OUT"]; FM = float(os.environ.get("F23_FM", "0.95")); F1 = os.environ.get("F23_FIG1_OUT", os.path.expanduser("~/fig1_run/out/fig1/"))
OD = OUT + "multivar/"; os.makedirs(OD, exist_ok=True)
lt = pd.read_csv(W + "pilot/universe_ml2_inputs/locus_table_ml2.tsv", sep="\t")
cat = pd.read_csv(F1 + "locus_catalog_features.csv"); ann = pd.read_csv(F1 + "locus_annotation_dist.csv").drop_duplicates(["chrom", "start_0based", "end_1based"])
m = lt.merge(cat[["LocusId", "GencodeGeneRegion"]], on="LocusId", how="left").merge(ann, on=["chrom", "start_0based", "end_1based"], how="left").rename(columns={"new_index": "bed_idx"})
T = pd.read_csv(OUT + "fig2_sum/locus_table.csv"); fin = pd.read_csv(OUT + "fig_sum_final/final_loci.csv")
T = T[(T.status == "ok") & T.meta_beta.notna()]
conf = set(fin.loc[(fin.susie_pip_repeat > 0.95) & (fin.finemap_pip_repeat > FM), "bed_idx"].astype(int))
d = m[m.bed_idx.isin(T.bed_idx)].merge(T[["bed_idx", "w_ncpg"]], on="bed_idx"); y = d.bed_idx.isin(conf).values.astype(int)
mp = pd.read_csv(OUT + "locus_packed_map.csv"); rowof = dict(zip(mp.bed_idx.values, range(len(mp)))); Lm = np.load(OUT + "len_sum.npy", mmap_mode="r")
rows = np.array([rowof[int(b)] for b in d.bed_idx]); order = np.argsort(rows); sd = np.empty(len(d)); sd[order] = np.nanstd(np.asarray(Lm[rows[order]], dtype=np.float32), axis=1)
d["sd"] = sd; d = d.assign(y=y); keep = (d.sd > 0) & d.CanonicalMotif.notna(); d = d[keep].reset_index(drop=True); y = d.y.values
print("loci", len(d), "confirmed", int(y.sum()))
mot = d.ReferenceMotif.astype(str); canon = d.CanonicalMotif.astype(str)
cols = {}
for g in ["5' UTR", "3' UTR", "CDS", "exon", "promoter", "intergenic"]: cols["element: " + g] = (d.GencodeGeneRegion == g).astype(float).values
cols["CGI overlap"] = (d.cpgi_distance_bp == 0).astype(float).values; cols["CGI within 1 kb (not overlapping)"] = ((d.cpgi_distance_bp > 0) & (d.cpgi_distance_bp <= 1000)).astype(float).values
cols["TSS within 1 kb"] = (d.TSS_dist <= 1000).astype(float).values
G_el = list(cols)
cols["motif length (log2 bp)"] = np.log2(mot.str.len().values); G_len = ["motif length (log2 bp)"]
ncpg = np.array([(s + s[0]).count("CG") for s in canon]); cols["motif has CpG"] = (ncpg > 0).astype(float); cols["CpGs per repeat unit"] = ncpg.astype(float); G_cpg = ["motif has CpG", "CpGs per repeat unit"]
cols["log SD of repeat length"] = np.log(d.sd.values); cols["log window CpGs"] = np.log(d.w_ncpg.clip(lower=1).values); G_det = ["log SD of repeat length", "log window CpGs"]
X = pd.DataFrame(cols); Xs = (X - X.mean()) / X.std().replace(0, 1)
motifs = sorted(canon.unique()); Mm = np.zeros((len(d), len(motifs)), dtype=np.float32); idx = {k: i for i, k in enumerate(motifs)}
for i, k in enumerate(canon): Mm[i, idx[k]] = 1.0
BIG = 100.0
def fit(Xf, Mi, sm, tr):
    A = np.hstack([Xf * BIG] + ([Mi * sm] if Mi is not None else [])); lr = LogisticRegression(C=1.0, penalty="l2", solver="lbfgs", max_iter=6000); lr.fit(A[tr], y[tr]); return lr, A
def cv(groups, ident, sm=None, k=5, seed=3):
    Xf = Xs[sum(groups, [])].values if groups else np.zeros((len(d), 0)); pr = np.zeros(len(d))
    for tr, te in StratifiedKFold(k, shuffle=True, random_state=seed).split(Xf, y):
        if Xf.shape[1] == 0 and not ident: pr[te] = y[tr].mean(); continue
        lr, A = fit(Xf, Mm if ident else None, sm, tr); pr[te] = lr.predict_proba(A[te])[:, 1]
    return log_loss(y, pr), roc_auc_score(y, pr)
full = [G_det, G_el, G_len, G_cpg]
best = None
for sm in (0.2, 0.4, 0.8, 1.6, 3.2, 6.4):
    ll, au = cv(full, True, sm); print("lambda scale", sm, "cv logloss", round(ll, 5), "auc", round(au, 4)); best = (sm, ll, au) if (best is None or ll < best[1]) else best
SM = best[0]; print("chosen motif scale", SM)
null = log_loss(y, np.full(len(y), y.mean())); res = []
def rec(name, ll, au): res.append((name, ll, au, null - ll)); print(name, round(ll, 5), round(au, 4))
rec("detectability only", *cv([G_det], False)); rec("full model", *cv(full, True, SM))
names = {"genomic element": G_el, "motif length": G_len, "motif CpG content": G_cpg}
for nm, g in names.items():
    rec("add-one: " + nm, *cv([G_det, g], False)); rec("drop-one: " + nm, *cv([x for x in full if x is not g], True, SM))
rec("add-one: motif identity", *cv([G_det], True, SM)); rec("drop-one: motif identity", *cv(full, False))
pd.DataFrame(res, columns=["model", "cv_logloss", "cv_auc", "deviance_gain_vs_null_per_locus"]).to_csv(OD + "attribution.csv", index=False)
# final fit, penalised-Hessian Wald intervals for the fixed effects
tr = np.ones(len(d), bool); Xf = Xs.values; lr, A = fit(Xf, Mm, SM, tr); p = lr.predict_proba(A)[:, 1]; Wd = p * (1 - p)
P = np.concatenate([np.full(Xf.shape[1], 1.0), np.ones(Mm.shape[1])]); H = A.T @ (A * Wd[:, None]) + np.diag(P)
cov = np.linalg.inv(H); b = lr.coef_[0]; nf = Xf.shape[1]
beta = b[:nf] * BIG / X.std().replace(0, 1).values; se = np.sqrt(np.diag(cov)[:nf]) * BIG / X.std().replace(0, 1).values
out = pd.DataFrame({"feature": X.columns, "OR_per_unit": np.exp(beta), "lo": np.exp(beta - 1.96 * se), "hi": np.exp(beta + 1.96 * se), "p": 2 * norm.sf(np.abs(beta / se))})
out["OR_per_sd"] = np.exp(beta * X.std().values); out.to_csv(OD + "adjusted_or.csv", index=False)
bm = pd.DataFrame({"canonical_motif": motifs, "coef": b[nf:] * SM, "n_loci": Mm.sum(0), "n_confirmed": (Mm * y[:, None]).sum(0)}); bm["OR"] = np.exp(bm.coef)
bm.sort_values("coef", ascending=False).to_csv(OD + "motif_effects_INTERNAL.csv", index=False)
print(out.round(3).to_string()); print("motif effect SD", round(float(bm.coef.std()), 3)); print("DONE")
