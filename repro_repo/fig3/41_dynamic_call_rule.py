"""Stage 41: per-locus dynamic call rule (replaces flat p5/p95 band; frozen rule kept separately).
Per locus: robust length-trend fit of logit window methylation on common alleles (flat beyond the
longest common allele), per-allele variance = locus residual variance + binomial variance of the CpG
counts; one-sided z-test of each candidate allele; BH within locus and direction; call allele if
q<0.05 and |delta methylation|>=0.2; locus call = >=3 called alleles.
Calibration: 5-fold hold-out of common alleles, false-call rate of this rule and of the frozen p5/p95+w rule."""
import os, numpy as np, pandas as pd
from scipy.stats import norm
from scipy.special import expit

O = os.environ.get("F3_OUT", os.path.expanduser("~/fig3_hap/full"))
D = os.path.join(O, "dyn"); os.makedirs(D, exist_ok=True)
DMIN, MINC, ALPHA, NCALL = 0.2, 8, 0.05, 3
cl = pd.read_csv(O + "/common_cloud_INTERNAL.csv", usecols=["bed_idx", "len_bp", "cov", "nmod"])
cd = pd.read_csv(O + "/cand_alleles_INTERNAL.csv", usecols=["person", "hp", "bed_idx", "len_bp", "cov", "nmod", "L90", "gain", "loss"])
cl = cl[(cl["cov"] > 0) & (cl.len_bp > 0)]; cd = cd[(cd["cov"] > 0) & (cd.len_bp > 0)]


def lg(nmod, cov):
    return np.log((nmod + .5) / (cov - nmod + .5))


def fit(L, y):
    x = np.log(L); c0 = x.mean(); xc = x - c0
    w = np.ones(len(y)); a, b = np.median(y), 0.0
    for _ in range(6):
        X = np.c_[np.ones(len(y)), xc] if xc.std() > 1e-9 else np.ones((len(y), 1))
        sw = np.sqrt(w); beta = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)[0]
        a = beta[0]; b = beta[1] if len(beta) > 1 else 0.0
        r = y - (a + b * xc); s = 1.4826 * np.median(np.abs(r - np.median(r))) + 1e-6
        u = r / (4.685 * s); w = np.where(np.abs(u) < 1, (1 - u ** 2) ** 2, 0.0) + 1e-6
    return a, b, c0, s, x.max()


def stats(par, L, nmod, cov, vmed):
    a, b, c0, s, xmax = par
    pred = a + b * (np.minimum(np.log(L), xmax) - c0)
    pm = np.clip(expit(pred), .02, .98)
    v = 1.0 / (cov * pm * (1 - pm))
    s0sq = max(s ** 2 - vmed, 0.0) + 0.01
    z = (lg(nmod, cov) - pred) / np.sqrt(s0sq + v)
    return z, nmod / cov - expit(pred)


def bh(p):
    n = len(p); o = np.argsort(p); q = np.empty(n); r = p[o] * n / (np.arange(n) + 1)
    q[o] = np.minimum.accumulate(r[::-1])[::-1]; return np.minimum(q, 1)


rows, cal, AL = [], [], []
cg = dict(tuple(cl.groupby("bed_idx"))); kg = dict(tuple(cd.groupby("bed_idx")))
rng = np.random.default_rng(7)
for bi, c in cg.items():
    if len(c) < MINC: continue
    L = c.len_bp.values.astype(float); n_ = c.nmod.values.astype(float); cv = c["cov"].values.astype(float); y = lg(n_, cv)
    par = fit(L, y); pm0 = np.clip(expit(y), .02, .98); vmed = np.median(1 / (cv * pm0 * (1 - pm0)))
    g = kg.get(bi)
    if g is not None and len(g):
        z, dl = stats(par, g.len_bp.values.astype(float), g.nmod.values.astype(float), g["cov"].values.astype(float), vmed)
        pg, pl = norm.sf(z), norm.cdf(z); qg, ql = bh(pg), bh(pl)
        cg_ = (qg < ALPHA) & (dl >= DMIN); cl_ = (ql < ALPHA) & (dl <= -DMIN)
        AL.append(pd.DataFrame({"person": g.person.values, "bed_idx": bi, "hp": g.hp.values, "len_bp": g.len_bp.values, "dyn_gain": cg_, "dyn_loss": cl_}))
        rows.append((bi, len(c), len(g), int(cg_.sum()), int(cl_.sum()), int(g.gain.sum()), int(g.loss.sum())))
    fo = rng.permutation(len(c)) % 5; fg = fl = fog = fol = nn = 0
    for k in range(5):
        tr, te = fo != k, fo == k
        if tr.sum() < MINC or te.sum() == 0: continue
        pr = fit(L[tr], y[tr]); pmt = np.clip(expit(y[tr]), .02, .98); vm = np.median(1 / (cv[tr] * pmt * (1 - pmt)))
        z, dl = stats(pr, L[te], n_[te], cv[te], vm)
        fg += int(((norm.sf(z) < ALPHA) & (dl >= DMIN)).sum()); fl += int(((norm.cdf(z) < ALPHA) & (dl <= -DMIN)).sum())
        m_tr = (n_ / cv)[tr]; p5, p95 = np.percentile(m_tr, [5, 95]); w = p95 - p5; m_te = (n_ / cv)[te]
        fog += int((m_te > p95 + w).sum()); fol += int((m_te < p5 - w).sum()); nn += int(te.sum())
    if nn: cal.append((bi, nn, fg / nn, fl / nn, fog / nn, fol / nn))
R = pd.DataFrame(rows, columns=["bed_idx", "n_common", "n_cand", "dyn_n_gain", "dyn_n_loss", "frozen_n_gain", "frozen_n_loss"])
R["dyn_call_gain"] = R.dyn_n_gain >= NCALL; R["dyn_call_loss"] = R.dyn_n_loss >= NCALL
R["frozen_call_gain"] = R.frozen_n_gain >= NCALL; R["frozen_call_loss"] = R.frozen_n_loss >= NCALL
R.to_csv(D + "/calls_dyn.csv", index=False); pd.concat(AL).to_csv(D + "/dyn_alleles_INTERNAL.csv", index=False)
C = pd.DataFrame(cal, columns=["bed_idx", "n_heldout", "dyn_fpr_gain", "dyn_fpr_loss", "frozen_fpr_gain", "frozen_fpr_loss"]); C.to_csv(D + "/calibration_by_locus.csv", index=False)
print("loci assessed", len(R))
for d in ("gain", "loss"):
    print(d, "dyn calls", int(R["dyn_call_" + d].sum()), "frozen calls", int(R["frozen_call_" + d].sum()), "both", int((R["dyn_call_" + d] & R["frozen_call_" + d]).sum()))
w_ = C.n_heldout.values
print("weighted held-out false-call rate (common alleles):")
for k in ("dyn_fpr_gain", "dyn_fpr_loss", "frozen_fpr_gain", "frozen_fpr_loss"):
    print(k, round(float((C[k] * w_).sum() / w_.sum()), 4))
for b_, nm in ((12226, "AFF3"), (85918, "LINGO3")):
    print(nm, R[R.bed_idx == b_][["dyn_n_gain", "dyn_call_gain", "frozen_n_gain", "frozen_call_gain"]].to_dict("records"))
