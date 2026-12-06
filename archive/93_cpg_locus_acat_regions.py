#!/usr/bin/env python3
"""93: window-free locus test + data-driven regions from per-CpG methylation (pilot).
Per CpG: paired within-person difference (long minus short haplotype methylation fraction), t-test over persons.
Locus statistic: ACAT (Cauchy combination) over CpGs, calibrated by sign-flip permutation of whole-person difference vectors (keeps CpG correlation).
Regions: BH within locus (q<0.05), runs of CONSECUTIVE significant CpGs with the same sign. No bp window is set; search range = +-W of the repeat.
Parameters (stated, minimal): GAP=3 units to call a person phased; MINCOV=3 reads per haplotype per CpG; MINN=10 persons per CpG."""
import os, sys, numpy as np, pandas as pd
from scipy import stats
H = os.path.expanduser('~') + '/'; P = os.path.dirname(os.path.abspath(__file__)) + '/'; O = P + 'outputs/cpg_pilot/'
GAP = 3; W = int(sys.argv[2]) if len(sys.argv) > 2 else 2000; MINCOV = 3; MINN = 10; NP = int(sys.argv[1]) if len(sys.argv) > 1 else 500
loci = pd.read_csv(P + 'outputs/fig1/loci123.csv').set_index('idx'); per = pd.read_csv(O + 'persons.csv')
names = [l.strip() for l in open(H + 'cohort_v2/arrays/persons.txt')]; row = {n: i for i, n in enumerate(names)}
L1 = np.load(H + 'cohort_v2/arrays_hp_len/l1.npy', mmap_mode='r'); L2 = np.load(H + 'cohort_v2/arrays_hp_len/l2.npy', mmap_mode='r')
cols = ['hap', 'chrom', 'start', 'end', 'mod', 'typ', 'cov', 'nmod', 'nun', 'disc']
acc = {i: [] for i in loci.index}
for p in per.person:
    f = O + 'raw/%d.tsv.gz' % p
    if not os.path.exists(f) or str(p) not in row: continue
    r = row[str(p)]; d = pd.read_csv(f, sep='\t', header=None, names=cols).drop_duplicates()
    for i, lc in loci.iterrows():
        a, b = float(L1[r, i]), float(L2[r, i])
        if not (a > 0 and b > 0 and abs(a - b) >= GAP): continue
        s = d[(d.chrom == lc.chrom) & (d.start >= lc.s - W) & (d.start <= lc.e + W)]
        lh = 1 if a > b else 2
        Lg = s[s.hap == lh].set_index('start'); Sh = s[s.hap != lh].set_index('start')
        j = Lg.join(Sh, lsuffix='_l', rsuffix='_s', how='inner'); j = j[(j.cov_l >= MINCOV) & (j.cov_s >= MINCOV)]
        if len(j): acc[i].append(pd.Series((j.nmod_l / j.cov_l - j.nmod_s / j.cov_s).values, index=j.index, name=p))
def cpg_p(M):
    n = (~np.isnan(M)).sum(0); m = np.nanmean(M, 0); sd = np.nanstd(M, 0, ddof=1)
    with np.errstate(all='ignore'): t = m / (sd / np.sqrt(n))
    p = 2 * stats.t.sf(np.abs(t), np.maximum(n - 1, 1)); p[(n < MINN) | ~np.isfinite(p)] = np.nan
    return p, t, m, n
def acat(p):
    p = p[~np.isnan(p)]
    if len(p) < 3: return np.nan
    return float(np.mean(np.tan((0.5 - np.clip(p, 1e-15, 1)) * np.pi)))
rng = np.random.default_rng(11); rows = []; nullp = []
for i, lc in loci.iterrows():
    if len(acc[i]) < MINN: continue
    M = pd.concat(acc[i], axis=1).sort_index().T
    X = M.values; pos = M.columns.values
    p, t, m, n = cpg_p(X); T0 = acat(p)
    if np.isnan(T0): continue
    nul = []
    for b in range(NP):
        sg = rng.choice([-1.0, 1.0], size=X.shape[0])[:, None]; pb = cpg_p(X * sg)[0]; nul.append(acat(pb))
    nul = np.array(nul); pperm = (1 + np.sum(nul >= T0)) / (NP + 1)
    nullp.append(0.5 - np.arctan(nul[np.isfinite(nul)]) / np.pi)
    ok = ~np.isnan(p); q = np.full(len(p), np.nan); pv = p[ok]; o = np.argsort(pv)
    qq = np.minimum.accumulate((pv[o] * len(pv) / np.arange(1, len(pv) + 1))[::-1])[::-1]; q[np.where(ok)[0][o]] = qq
    sig = (q < 0.05) & ~np.isnan(q); sgn = np.sign(m)
    best = [None]; idxs = np.where(ok)[0]; run = []
    def flush(run):
        if not run: return
        sc = float(np.sum(np.abs(t[run])))
        if best[0] is None or sc > best[0][0]: best[0] = (sc, run[0], run[-1], len(run), float(np.mean(m[run])))
    for c in idxs:
        if sig[c] and (not run or sgn[c] == sgn[run[-1]]): run.append(c)
        else:
            flush(run); run = [c] if sig[c] else []
    flush(run)
    bb = best[0]
    if bb: rs, re_ = pos[bb[1]], pos[bb[2]]; dist = 0 if (re_ >= lc.s and rs <= lc.e) else min(abs(rs - lc.e), abs(re_ - lc.s)); reg = (rs, re_, bb[3], bb[4], dist)
    else: reg = (np.nan,) * 5
    rows.append((i, lc.cls, len(M), int(ok.sum()), T0, pperm, int(sig.sum()), *reg))
R = pd.DataFrame(rows, columns=['idx', 'cls', 'n_persons', 'n_cpg', 'acat_stat', 'p_perm', 'n_sig_cpg', 'reg_start', 'reg_end', 'reg_ncpg', 'reg_mean_delta', 'reg_dist_to_repeat'])
o = np.argsort(R.p_perm.values); pv = R.p_perm.values[o]; qq = np.minimum.accumulate((pv * len(pv) / np.arange(1, len(pv) + 1))[::-1])[::-1]
R['q_bh'] = np.nan; R.loc[R.index[o], 'q_bh'] = np.minimum(qq, 1)
old = pd.read_csv(O + 'cpg_vs_window_null.csv')[['idx', 'win']]; R = R.merge(old, on='idx', how='left')
R.to_csv(O + 'locus_acat_regions.csv', index=False)
allnull = np.concatenate(nullp)
print('loci tested', len(R), '| permutations', NP, '| analytic-ACAT null rejection at 0.05:', round(float((allnull < 0.05).mean()), 3))
print('perm p<0.05:', int((R.p_perm < 0.05).sum()), R[R.p_perm < 0.05].cls.value_counts().to_dict(), '| BH q<0.1:', int((R.q_bh < 0.1).sum()), R[R.q_bh < 0.1].cls.value_counts().to_dict())
h = R[R.q_bh < 0.1]
print('of BH<0.1 loci: 1 kb window |delta|<0.05 or NA (window screen would miss):', int(((h.win.abs() < 0.05) | h.win.isna()).sum()), 'of', len(h))
reg = h.dropna(subset=['reg_start']); print('regions for BH<0.1 loci:', len(reg), '| median width bp', int((reg.reg_end - reg.reg_start).median()) if len(reg) else 0, '| overlapping repeat:', int((reg.reg_dist_to_repeat == 0).sum()), '| within 1 kb:', int(((reg.reg_dist_to_repeat > 0) & (reg.reg_dist_to_repeat <= 1000)).sum()), '| 1-2 kb:', int((reg.reg_dist_to_repeat > 1000).sum()))
