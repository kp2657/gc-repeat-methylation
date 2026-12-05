#!/usr/bin/env python3
"""107: cross-fitted region test for the corrected paired window-free data (106a rows). Per locus, flank CpGs only (outside the TRGT tract), persons split into random halves (seed 7). Region called in one half (same-sign BH q<0.05 run of per-CpG one-sample t of long-minus-short, best run by sum |t|, at least MINREG CpGs), shift and p estimated in the other half as the person-level region mean (>=50% of region CpGs observed), both directions. Also locus-wide median CpG shift. Call = both directions same sign, p<0.05, |shift|>=0.05 each. Usage: python 107_paired_crossfit.py NWORK [hits] [chr,..]; env MINREG (default 3)."""
import os, sys, glob, time, importlib.util, numpy as np, pandas as pd
from multiprocessing import Pool
from scipy import stats
D = os.path.dirname(os.path.abspath(__file__)) + '/'
NWK = int(sys.argv[1]) if len(sys.argv) > 1 else 2; HITS = len(sys.argv) > 2 and sys.argv[2] == 'hits'; CHRARG = sys.argv[3] if len(sys.argv) > 3 else ''
MINREG = int(os.environ.get('MINREG', 3))
sys.argv = ['x', '10', '1']
spec = importlib.util.spec_from_file_location('m103', D + '103_cpg_person_level_window_free.py')
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
PV = D + 'outputs/cpg_all/' + ('paired_rows_hits/' if HITS else 'paired_rows/'); RES = D + 'outputs/cpg_all/' + ('results_crossfit_hits/' if HITS else 'results_crossfit_null/'); os.makedirs(RES, exist_ok=True)
def bh(p):
    n = len(p); o = np.argsort(p); q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / (np.arange(n) + 1))[::-1])[::-1]; return np.minimum(q, 1)
def call_region(X):
    n = np.isfinite(X).sum(0); ok = n >= m.MINN
    with np.errstate(all='ignore'):
        mu = np.nanmean(X, 0); sd = np.nanstd(X, 0, ddof=1); t = mu / (sd / np.sqrt(n)); p = 2 * stats.t.sf(np.abs(t), n - 1)
    idx = np.where(ok & np.isfinite(p))[0]
    if len(idx) < MINREG: return None
    q = bh(p[idx]); sig = q < 0.05; best = None; i = 0
    while i < len(idx):
        if not sig[i]: i += 1; continue
        sg = np.sign(t[idx[i]]); j = i
        while j + 1 < len(idx) and sig[j + 1] and np.sign(t[idx[j + 1]]) == sg: j += 1
        if j - i + 1 >= MINREG:
            sc = np.abs(t[idx[i:j + 1]]).sum()
            if best is None or sc > best[0]: best = (sc, idx[i:j + 1], sg)
        i = j + 1
    return best
def test(X, cols):
    Y = X[:, cols]; fr = np.isfinite(Y).mean(1); y = np.where(fr >= 0.5, np.nanmean(Y, 1), np.nan); y = y[np.isfinite(y)]
    if len(y) < m.MINN: return np.nan, np.nan, len(y)
    t, p = stats.ttest_1samp(y, 0.0); return float(y.mean()), float(p), len(y)
def run_chrom(c):
    t0 = time.time(); z = np.load(PV + 'phase.npz'); loci = z['loci']; g = m.setup(); bed = g['bed']
    fs = sorted(glob.glob(PV + 'w*_b*_c%d.npy' % c)); cols_ = ['idx', 'chrom', 'n_pers', 'n_flank_cpg', 'loc_med_shift']
    if not fs: pd.DataFrame([]).to_csv(RES + 'chr%d.csv' % c, index=False); return c
    A = np.concatenate([np.load(f) for f in fs]); A = A[np.argsort(A['k'], kind='stable')]; ks, st = np.unique(A['k'], return_index=True); en = np.append(st[1:], len(A)); rng = np.random.default_rng(7 + c); out = []
    for k, a, b in zip(ks, st, en):
        j = int(loci[k]); s_, e_ = int(bed[j][1]), int(bed[j][2]); R = A[a:b]; R = R[(R['pos'] < s_) | (R['pos'] > e_)]
        if len(R) == 0: continue
        pp_ = np.unique(R['p'])
        if len(pp_) < 2 * m.MINN: continue
        ap = np.unique(R['pos']); M = np.full((len(pp_), len(ap)), np.nan); M[np.searchsorted(pp_, R['p']), np.searchsorted(ap, R['pos'])] = R['d']
        M = M * rng.choice([-1.0, 1.0], size=(len(pp_), 1)); half = rng.integers(0, 2, len(pp_)); row = dict(idx=j, chrom=bed[j][0], n_pers=len(pp_), n_flank_cpg=len(ap), loc_med_shift=float(np.nanmedian(np.nanmean(M, 0))))
        for nm_, (dA, dB) in dict(AB=(0, 1), BA=(1, 0)).items():
            best = call_region(M[half == dA])
            row[nm_ + '_region'] = best is not None
            if best is None: continue
            cols = best[1]; bt, pv, nt = test(M[half == dB], cols)
            row.update({nm_ + '_ncpg': len(cols), nm_ + '_start': int(ap[cols[0]]), nm_ + '_end': int(ap[cols[-1]]), nm_ + '_beta': bt, nm_ + '_p': pv, nm_ + '_same': bool(np.sign(bt) == best[2]), nm_ + '_ntest': nt})
        out.append(row)
    d = pd.DataFrame(out)
    if len(d) and 'AB_beta' in d and 'BA_beta' in d:
        d['cf_call'] = (d.AB_same.fillna(False).astype(bool) & d.BA_same.fillna(False).astype(bool) & (d.AB_p < 0.05) & (d.BA_p < 0.05) & (d.AB_beta.abs() >= 0.05) & (d.BA_beta.abs() >= 0.05))
    d.to_csv(RES + 'chr%d.csv' % c, index=False); print('chr', c, 'done', len(d), round(time.time() - t0), 's', flush=True); return c
if __name__ == '__main__':
    chrs = [int(x) for x in CHRARG.split(',')] if CHRARG else list(range(1, 25))
    with Pool(NWK, maxtasksperchild=1) as pool: print(pool.map(run_chrom, chrs, chunksize=1))
