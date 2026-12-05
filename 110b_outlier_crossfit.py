#!/usr/bin/env python3
"""110b: random-half replication of person-level carrier-vs-control CpG regions at candidate loci. Region called in half A (same-sign BH q<0.05 run), tested in half B (OLS carrier + age + male + ancestry dummies + PC1-16), and swapped. Reports coverage balance and ancestry balance. Controls: pos (8 detected hits), neg (200 random q>=0.5 loci)."""
import os, sys, glob, json, time, importlib.util, numpy as np, pandas as pd
from scipy import stats
H = os.path.expanduser('~') + '/'; D = os.path.dirname(os.path.abspath(__file__)) + '/'
OUT = D + 'outputs/cpg_all/'; CR = OUT + 'outlier_rows/'
sys.argv = ['x', '10', '1']
spec = importlib.util.spec_from_file_location('m103', D + '103_cpg_person_level_window_free.py')
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
G = m.setup(); pers = G['pers']; NPER = len(pers)
cv = pd.read_csv(OUT + '../fig1/person_covariates.csv'); assert list(cv.person) == pers
anc = cv.anc.astype(str).values; male = cv.male.astype(float).values; age = cv.age.astype(float).values
pc = pd.read_csv(H + 'ancestry_preds.tsv', sep=chr(9), usecols=['research_id', 'pca_features']).set_index('research_id')
PC = np.full((NPER, 16), np.nan)
for i, p in enumerate(pers):
    if p in pc.index: PC[i] = json.loads(pc.pca_features[p])[:16]
okcov = np.isfinite(PC).all(1) & np.isfinite(age) & np.isfinite(male)
dum = pd.get_dummies(pd.Series(anc), drop_first=True).astype(float).values
X0 = np.column_stack([np.ones(NPER), age, male, dum, PC])
noneur = (anc != 'eur')
rng = np.random.default_rng(7); half = rng.integers(0, 2, NPER)
sel = pd.read_csv(CR + 'selection.csv')
def bh(p):
    p = np.asarray(p); n = len(p); o = np.argsort(p); q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / (np.arange(n) + 1))[::-1])[::-1]; return np.minimum(q, 1)
def welch(M, car, ctl):
    A = M[car]; B = M[ctl]; na = np.isfinite(A).sum(0); nb = np.isfinite(B).sum(0)
    ma = np.nanmean(A, 0); mb = np.nanmean(B, 0); va = np.nanvar(A, 0, ddof=1); vb = np.nanvar(B, 0, ddof=1)
    se2 = va / na + vb / nb; t = (ma - mb) / np.sqrt(se2); df = se2 ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
    p = 2 * stats.t.sf(np.abs(t), df); ok = (na >= 5) & (nb >= 10) & np.isfinite(p)
    return t, p, ma - mb, ok
def call_region(M, car, ctl):
    t, p, d, ok = welch(M, car, ctl)
    if ok.sum() < 3: return None
    idx = np.where(ok)[0]; q = bh(p[idx]); sig = q < 0.05; best = None
    i = 0
    while i < len(idx):
        if not sig[i]: i += 1; continue
        s = np.sign(t[idx[i]]); j = i
        while j + 1 < len(idx) and sig[j + 1] and np.sign(t[idx[j + 1]]) == s: j += 1
        sc = np.abs(t[idx[i:j + 1]]).sum()
        if best is None or sc > best[0]: best = (sc, idx[i], idx[j], s, float(np.nanmean(d[idx[i:j + 1]])))
        i = j + 1
    return best
def ols(y, X):
    ok = np.isfinite(y) & np.isfinite(X).all(1); y = y[ok]; X = X[ok]
    if len(y) < X.shape[1] + 10: return np.nan, np.nan, np.nan
    b, *_ = np.linalg.lstsq(X, y, rcond=None); r = y - X @ b; dfree = len(y) - X.shape[1]
    s2 = (r @ r) / dfree; cov = s2 * np.linalg.pinv(X.T @ X); se = np.sqrt(cov[-1, -1]); t = b[-1] / se
    return b[-1], t, 2 * stats.t.sf(abs(t), dfree)
rows = []; t0 = time.time()
for r in sel.itertuples():
    j = int(r.idx); fs = glob.glob(CR + 's*_%d.npy' % j)
    if not fs: rows.append(dict(idx=j, grp=r.grp, note='no_rows')); continue
    a = np.concatenate([np.load(f) for f in fs]); u = np.unique(a['pos']); col = np.searchsorted(u, a['pos'])
    M = np.full((NPER, len(u)), np.nan, np.float32); C = np.full((NPER, len(u)), np.nan, np.float32)
    good = a['cov'] >= 3; M[a['p'][good], col[good]] = a['nm'][good] / a['cov'][good]; C[a['p'], col] = a['cov']
    thr, Lb, Sb = m.thr_for(G, j); mx = np.fmax(Lb, Sb); have = np.isfinite(mx) & (mx > 0) & okcov
    big = have & (mx >= thr); ctl = have & ~big
    row = dict(idx=j, grp=r.grp, n_car=int(big.sum()), n_ctl=int(ctl.sum()), noneur_car=float(noneur[big].mean()) if big.any() else np.nan, noneur_ctl=float(noneur[ctl].mean()))
    for name, (dA, dB) in dict(AB=(0, 1), BA=(1, 0)).items():
        carA = np.where(big & (half == dA))[0]; ctlA = np.where(ctl & (half == dA))[0]
        reg = call_region(M, carA, ctlA) if len(carA) >= 5 else None
        if reg is not None and (reg[2] - reg[1] + 1) < 5: reg = None
        row[name + '_region'] = reg is not None
        if reg is None: continue
        _, i0, i1, sg, dl = reg; cols = slice(i0, i1 + 1)
        row[name + '_len_bp'] = int(u[i1] - u[i0]); row[name + '_ncpg'] = int(i1 - i0 + 1); row[name + '_delta_disc'] = dl; row[name + '_lo'] = int(u[i0]); row[name + '_hi'] = int(u[i1]); cc = C[:, cols]; row[name + '_cov_car'] = float(np.nanmean(cc[big])); row[name + '_cov_ctl'] = float(np.nanmean(cc[ctl]))
        ym = M[:, cols]; frac = np.isfinite(ym).mean(1); y = np.where(frac >= 0.5, np.nanmean(ym, 1), np.nan)
        tm = (half == dB) & have; X = np.column_stack([big.astype(float), X0]); X = np.column_stack([X0, big.astype(float)])
        b, t, p = ols(y[tm], X[tm]); row[name + '_n_car_test'] = int((big & (half == dB)).sum())
        row[name + '_beta_adj'] = b; row[name + '_p_adj'] = p; row[name + '_same_sign'] = bool(np.sign(b) == sg); row[name + '_rep'] = bool(np.sign(b) == sg and p < 0.05)
        cm = np.nanmean(C[:, cols], 1); row[name + '_cov_car'] = float(np.nanmean(cm[big])); row[name + '_cov_ctl'] = float(np.nanmean(cm[ctl]))
    rows.append(row)
    if len(rows) % 25 == 0: print(len(rows), round(time.time() - t0), flush=True)
pd.DataFrame(rows).to_csv(OUT + 'outlier_crossfit_INTERNAL.csv', index=False); print('done', len(rows))
