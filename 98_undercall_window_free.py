#!/usr/bin/env python3
"""98: window-free undercalling test on outlier-tested NON-hit loci (fast subset).
Carrier = person with an outlier allele (script-21 threshold), phased (|l1-l2|>=GAP) and long haplotype >= threshold; value = methylation of the outlier haplotype per CpG.
Control = fetched non-carrier in the same ancestry x sex x age-decade stratum; value = both haplotypes pooled per CpG.
Per CpG: Welch t carrier vs control (MINCOV 3 reads per person-CpG, MINN 5 per group). Locus statistic: ACAT over CpGs, calibrated by label permutation WITHIN strata (NP).
Regions: BH q<0.05 within locus, runs of consecutive same-sign CpGs, search range +-W. BH across loci on the permutation p. Usage: python 98_undercall_window_free.py NP W"""
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)) + "/"; sys.path.insert(0, HERE)
from config import IN, OUT, THRESH
import numpy as np, pandas as pd
from scipy import stats
NP = int(sys.argv[1]) if len(sys.argv) > 1 else 300; W = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
GAP = 3; MINCOV = 3; MINN = 5; H = os.path.expanduser("~") + "/"; P = IN + "trgt_parsed/"; O = OUT + "undercall/"
pers = [int(l.strip()) for l in open(H + "trgt_parsed/persons.txt")]; cov = pd.read_csv(OUT + "fig1/person_covariates.csv"); assert list(cov.person) == pers
names = [l.strip() for l in open(H + "cohort_v2/arrays/persons.txt")]; crow = {n: i for i, n in enumerate(names)}
L1 = np.load(H + "cohort_v2/arrays_hp_len/l1.npy", mmap_mode="r"); L2 = np.load(H + "cohort_v2/arrays_hp_len/l2.npy", mmap_mode="r")
Lg = np.load(P + "long_len_loci_major.npy", mmap_mode="r"); Sh = np.load(P + "short_len_loci_major.npy", mmap_mode="r")
bed = [l.rstrip().split(chr(9)) for l in open(IN + "trgt_v2/adv12034.trgt.bed")]
mlen = np.array([len(b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0]) for b in bed])
el = pd.read_csv(OUT + "fig1/outlier_methylation_eligibility.csv").set_index("idx"); loci = pd.read_csv(O + "loci_fast.csv").merge(pd.read_csv(O + "loci_nonhit.csv"), on="idx")
strata = (cov.anc.astype(str) + "|" + cov.male.astype(str) + "|" + (cov.age // 10).astype(str)).values
ok = np.isfinite(cov.age.values.astype(float)) & np.isfinite(cov.male.values.astype(float))
done = sorted(int(f.split(".")[0]) for f in os.listdir(O + "raw")); pidx = {p: i for i, p in enumerate(pers)}; done = [p for p in done if p in pidx and str(p) in crow]
print("fetched persons", len(done), "| loci", len(loci), flush=True)
cols = ["hap", "chrom", "start", "end", "mod", "typ", "cov", "nmod", "nun", "disc"]
raw = {}
for p in done:
    d = pd.read_csv(O + "raw/%d.tsv.gz" % p, sep="\t", header=None, names=cols).drop_duplicates()
    raw[p] = {c: (g.sort_values("start")) for c, g in d.groupby("chrom")}
def window(p, chrom, a, b):
    g = raw[p].get(chrom)
    if g is None: return None
    s = g.start.values; i = np.searchsorted(s, a); j = np.searchsorted(s, b, side="right"); return g.iloc[i:j]
def thr_for(j):
    Lb = np.asarray(Lg[j], float); Sb = np.asarray(Sh[j], float); allb = np.concatenate([Lb, Sb]); allb = allb[np.isfinite(allb) & (allb > 0)]
    p90 = np.percentile(allb, 90); med = np.median(allb); u = np.unique(allb[allb > med]); thr = np.inf
    if el.loc[j, "ratio_rule"]: thr = min(thr, THRESH * p90)
    if el.loc[j, "gap_rule"] and len(u) >= 2: v = np.concatenate([[med], u]); i = int(np.diff(v).argmax()); thr = min(thr, u[i])
    return thr, Lb, Sb
def tstats(X, g):
    a = g == 1; b = ~a
    def mv(Z):
        n = (~np.isnan(Z)).sum(0); m = np.nanmean(Z, 0); v = np.nanvar(Z, 0, ddof=1); return n, m, v
    with np.errstate(all="ignore"):
        na, ma, va = mv(X[a]); nb, mb, vb = mv(X[b]); se = np.sqrt(va / na + vb / nb); t = (ma - mb) / se
        dfw = se ** 4 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1)); p = 2 * stats.t.sf(np.abs(t), np.maximum(dfw, 1))
    p[(na < MINN) | (nb < MINN) | ~np.isfinite(p)] = np.nan; return p, t, ma - mb
def acat(p):
    p = p[~np.isnan(p)]; return float(np.mean(np.tan((0.5 - np.clip(p, 1e-15, 1)) * np.pi))) if len(p) >= 3 else np.nan
rng = np.random.default_rng(13); rows = []; nulls = []
for lc in loci.itertuples():
    j = lc.idx; thr, Lb, Sb = thr_for(j); T = thr / mlen[j] - 1e-9; a0, b0 = lc.s - W, lc.e + W
    big = (np.nan_to_num(Lb, nan=0) >= thr) | (np.nan_to_num(Sb, nan=0) >= thr); vals = {}; grp = {}
    for p in done:
        i = pidx[p]
        if not ok[i]: continue
        r = crow[str(p)]; l1, l2 = float(L1[r, j]), float(L2[r, j]); w = window(p, lc.chrom, a0, b0)
        if w is None or not len(w): continue
        if big[i]:
            if not (l1 > 0 and l2 > 0 and abs(l1 - l2) >= GAP): continue
            lh = 1 if l1 > l2 else 2
            if max(l1, l2) < T: continue
            x = w[w.hap == lh]; x = x[x.cov >= MINCOV]; vals[p] = pd.Series((x.nmod / x.cov).values, index=x.start.values); grp[p] = 1
        else:
            x = w.groupby("start")[["nmod", "cov"]].sum(); x = x[x.cov >= MINCOV]; vals[p] = x.nmod / x.cov; grp[p] = 0
    ps = [p for p in vals if len(vals[p])]; g = np.array([grp[p] for p in ps])
    if g.sum() < MINN or (1 - g).sum() < MINN: continue
    st = np.array([strata[pidx[p]] for p in ps]); keep = np.isin(st, np.unique(st[g == 1])); ps = [p for p, k in zip(ps, keep) if k]; g = g[keep]; st = st[keep]
    if g.sum() < MINN or (1 - g).sum() < MINN: continue
    M = pd.concat([vals[p].rename(p) for p in ps], axis=1).sort_index().T; X = M.values; pos = M.columns.values
    p0, t0, d0 = tstats(X, g); T0 = acat(p0)
    if np.isnan(T0): continue
    ex = 0; nl = []
    idx_by = [np.where(st == s)[0] for s in np.unique(st)]
    for b in range(NP):
        gp = g.copy()
        for ii in idx_by: gp[ii] = rng.permutation(g[ii])
        Tb = acat(tstats(X, gp)[0]); nl.append(Tb); ex += Tb >= T0
    pperm = (1 + ex) / (NP + 1); nl = np.array([x for x in nl if np.isfinite(x)]); nulls.append(0.5 - np.arctan(nl) / np.pi)
    ok2 = ~np.isnan(p0); q = np.full(len(p0), np.nan); pv = p0[ok2]; o = np.argsort(pv)
    qq = np.minimum.accumulate((pv[o] * len(pv) / np.arange(1, len(pv) + 1))[::-1])[::-1]; q[np.where(ok2)[0][o]] = qq
    sig = (q < 0.05) & ~np.isnan(q); sgn = np.sign(d0); best = None; run = []
    def flush(run, best):
        if run:
            sc = float(np.sum(np.abs(t0[run])))
            if best is None or sc > best[0]: return (sc, run[0], run[-1], len(run), float(np.mean(d0[run])))
        return best
    for c in np.where(ok2)[0]:
        if sig[c] and (not run or sgn[c] == sgn[run[-1]]): run.append(c)
        else: best = flush(run, best); run = [c] if sig[c] else []
    best = flush(run, best)
    if best: rs, re_ = pos[best[1]], pos[best[2]]; dist = 0 if (re_ >= lc.s and rs <= lc.e) else min(abs(rs - lc.e), abs(re_ - lc.s)); reg = (rs, re_, best[3], best[4], dist)
    else: reg = (np.nan,) * 5
    rows.append((j, int(g.sum()), int((1 - g).sum()), int(ok2.sum()), T0, pperm, int(sig.sum()), *reg))
R = pd.DataFrame(rows, columns=["idx", "n_carrier", "n_control", "n_cpg", "acat_stat", "p_perm", "n_sig_cpg", "reg_start", "reg_end", "reg_ncpg", "reg_mean_delta", "reg_dist_to_repeat"])
o = np.argsort(R.p_perm.values); pv = R.p_perm.values[o]; qq = np.minimum.accumulate((pv * len(pv) / np.arange(1, len(pv) + 1))[::-1])[::-1]
R["q_bh"] = np.nan; R.loc[R.index[o], "q_bh"] = np.minimum(qq, 1); R.to_csv(O + "undercall_window_free_W%d_INTERNAL.csv" % W, index=False)
an = np.concatenate(nulls)
print("loci tested", len(R), "| permutations", NP, "| analytic-ACAT null rejection at 0.05:", round(float((an < 0.05).mean()), 3))
print("perm p<0.05:", int((R.p_perm < 0.05).sum()), "(expected by chance %.0f)" % (0.05 * len(R)), "| p<0.01:", int((R.p_perm < 0.01).sum()), "| BH q<0.1:", int((R.q_bh < 0.1).sum()), "| BH q<0.05:", int((R.q_bh < 0.05).sum()))
h = R[R.q_bh < 0.1].dropna(subset=["reg_start"])
print("BH<0.1 with region:", len(h), "| |region delta|>=0.05:", int((h.reg_mean_delta.abs() >= 0.05).sum()), "| up:", int((h.reg_mean_delta > 0).sum()), "down:", int((h.reg_mean_delta < 0).sum()), "| region overlapping repeat:", int((h.reg_dist_to_repeat == 0).sum()), "within 1 kb:", int(((h.reg_dist_to_repeat > 0) & (h.reg_dist_to_repeat <= 1000)).sum()), "1-2 kb:", int((h.reg_dist_to_repeat > 1000).sum()))
print("done")
