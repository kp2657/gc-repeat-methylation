#!/usr/bin/env python3
"""107c: coverage-balance requirement for the cross-fit calls. For each locus, long and short coverage summed over the called region CpGs (union of AB and BA regions) from the stored 106a rows (cl, cs). covdiff = |cl-cs| / mean(cl,cs); balanced if covdiff <= 0.10 (same definition as the 106b check). Adds cov_long, cov_short, covdiff, balanced, cf_call_bal. Usage: python 107c_coverage_balance.py [hits]"""
import os, sys, glob, numpy as np, pandas as pd
D = os.path.dirname(os.path.abspath(__file__)) + '/'
HITS = len(sys.argv) > 1 and sys.argv[1] == 'hits'
RD = D + 'outputs/cpg_all/' + ('paired_rows_hits/' if HITS else 'paired_rows/')
TB = D + 'outputs/cpg_all/' + ('crossfit_hits_INTERNAL.csv' if HITS else 'crossfit_nonhits_INTERNAL.csv')
t = pd.read_csv(TB)
ph = np.load(RD + 'phase.npz', allow_pickle=True)
loci = np.asarray(ph['loci']); print('loci', len(loci), 'table', len(t), 'overlap', len(set(loci.tolist()) & set(t.idx.tolist())), flush=True)
pos_of = {int(v): i for i, v in enumerate(loci)}
lo = np.full(len(loci), np.inf); hi = np.full(len(loci), -np.inf)
for r in t.itertuples():
    k = pos_of.get(int(r.idx))
    if k is None: continue
    for a, b in ((r.AB_start, r.AB_end), (r.BA_start, r.BA_end)):
        if np.isfinite(a) and np.isfinite(b):
            lo[k] = min(lo[k], a); hi[k] = max(hi[k], b)
CL = np.zeros(len(loci)); CS = np.zeros(len(loci))
fs = sorted(glob.glob(RD + 'w*_b*_c*.npy')); print('files', len(fs), flush=True)
for i, f in enumerate(fs):
    a = np.load(f)
    if len(a) == 0: continue
    k = a['k']; m = (a['pos'] >= lo[k]) & (a['pos'] <= hi[k])
    if m.any():
        CL += np.bincount(k[m], weights=a['cl'][m], minlength=len(loci)); CS += np.bincount(k[m], weights=a['cs'][m], minlength=len(loci))
    if i % 50 == 0: print(i, flush=True)
cl = np.array([CL[pos_of[int(x)]] if int(x) in pos_of else np.nan for x in t.idx]); cs = np.array([CS[pos_of[int(x)]] if int(x) in pos_of else np.nan for x in t.idx])
t['cov_long'] = cl; t['cov_short'] = cs
t['covdiff'] = np.abs(cl - cs) / ((cl + cs) / 2)
t['balanced'] = t.covdiff <= 0.10
t['cf_call_bal'] = (t.cf_call == True) & t.balanced
out = TB.replace('_INTERNAL.csv', '_bal_INTERNAL.csv'); t.to_csv(out, index=False); print('wrote', out, flush=True)
c = t[t.cf_call == True]
print('calls', len(c), 'balanced', int(c.balanced.sum()), 'median covdiff', round(float(c.covdiff.median()), 3), 'calls with no coverage', int(c.covdiff.isna().sum()))
print('ncpg>=5 calls', int(((c.AB_ncpg >= 5) & (c.BA_ncpg >= 5)).sum()), 'balanced', int(((c.AB_ncpg >= 5) & (c.BA_ncpg >= 5) & c.balanced).sum()))
print('imbalanced share all tested', round(float((t.covdiff > 0.10).mean()), 3), 'call rate balanced', round(float((t[t.balanced].cf_call == True).mean()), 3), 'imbalanced', round(float((t[t.covdiff > 0.10].cf_call == True).mean()), 3))
