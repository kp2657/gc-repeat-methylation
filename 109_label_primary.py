#!/usr/bin/env python3
"""109: step-off / graded labels for the fine-mapped primary loci, using the agreed 25 Nov rule unchanged: length-level means of flank methylation (lengths with >=3 alleles, >=6 lengths; 57), equal-weight constrained logistic fit (65: >=3 lengths each side, width >= range/200, soft-L1), well fit = R2 >= 0.5 and SNR >= 3 (66), step-off = well fit and concentration >= 4, graded = well fit and concentration < 4, else unclassified. Loci already labelled in rep_step_graded_final.csv keep their labels. Direction = sign of the cross-fit long-minus-short shift. Output outputs/fig1/primary_step_graded.csv."""
import os, sys, pickle, numpy as np, pandas as pd
from scipy.optimize import least_squares
HERE = os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); os.chdir(HERE)
exec(open(HERE + '53_stepgraded_lib.py').read())
B = HERE + 'outputs/fig1/'
t = pd.read_csv(HERE + 'outputs/cpg_all/region_means/targets.csv'); t['k'] = range(len(t))
sg = pd.read_csv(HERE + 'outputs/cpg_all/susie_all_INTERNAL.csv'); st = pd.read_csv(HERE + 'outputs/cpg_all/susie_step_all_INTERNAL.csv')
rs = set(sg[sg.cls == 'repeat'].k) | set(st[st.cls_new == 'repeat'].k); P = t[t.k.isin(rs)].copy(); print('primary', len(P), flush=True)
old = pd.read_csv(B + 'rep_step_graded_final.csv').set_index('idx')
def logi(p, x): return p[0] + (p[1] - p[0]) / (1 + np.exp(-(x - p[2]) / p[3]))
MS = 3; rows = []
for r in P.itertuples():
    j = int(r.idx); d = dict(idx=j, k=int(r.k), grp=r.grp, dir=('up' if r.beta > 0 else 'down'))
    if j in old.index: d.update(src='old', cls=old.loc[j, 'cls'], n_len=old.loc[j, 'n_len'], conc=old.loc[j, 'conc'], r2u=old.loc[j, 'r2u'], snru=old.loc[j, 'snru']); rows.append(d); continue
    d['src'] = 'new'
    try:
        ln, mf, cc = alleles(j); k = ~np.isnan(ln) & ~np.isnan(mf); ln, mf, cc = ln[k], mf[k], np.maximum(cc[k], 1)
        lv = np.round(ln).astype(int); df = pd.DataFrame({'l': lv, 'm': mf * cc, 'c': cc, 'n': 1}).groupby('l').sum(); df = df[df.n >= 3]
    except Exception as e: d.update(cls='no_data', note=str(e)[:80]); rows.append(d); continue
    if len(df) < 6: d.update(cls='too_few_lengths', n_len=len(df)); rows.append(d); continue
    x = df.index.values.astype(float); y = (df.m / df.c).values; N = len(x)
    if N < 2 * MS + 2: d.update(cls='too_few_lengths', n_len=N); rows.append(d); continue
    R = x.max() - x.min(); gap = np.median(np.diff(x)); xl = x[MS - 1] + 0.5 * gap; xh = x[N - MS] - 0.5 * gap
    A = np.vstack([np.ones_like(x), x]).T; co = np.linalg.lstsq(A, y, rcond=None)[0]; tot = ((y - y.mean()) ** 2).sum(); best = None
    for q in np.linspace(0.1, 0.9, 7):
        for sc in (0.03, 0.1, 0.3):
            p0 = [y[:MS].mean(), y[-MS:].mean(), xl + q * (xh - xl), max(sc * R, R / 200)]
            try: f = least_squares(lambda p: (y - logi(p, x)), p0, bounds=([0, 0, xl, R / 200], [1, 1, xh, 2 * R]), loss='soft_l1', f_scale=0.02)
            except Exception: continue
            c = ((y - logi(f.x, x)) ** 2).sum()
            if best is None or c < best[0]: best = (c, f.x)
    if best is None: d.update(cls='fit_failed', n_len=N); rows.append(d); continue
    c, p = best; gx = np.linspace(x.min(), x.max(), 400); cu = logi(p, gx); dd = np.gradient(cu, gx); dm = cu[-1] - cu[0]
    conc = np.abs(dd).max() * R / max(abs(dm), 1e-9); r2u = 1 - c / tot; snru = abs(p[1] - p[0]) / max(np.sqrt(c / N), 1e-9); ok = (r2u >= 0.5) and (snru >= 3)
    d.update(n_len=N, conc=conc, r2u=r2u, snru=snru, cls=('step_off' if ok and conc >= 4 else ('graded' if ok else 'unclassified'))); rows.append(d)
    if len(rows) % 25 == 0: print(len(rows), flush=True)
o = pd.DataFrame(rows); o.to_csv(B + 'primary_step_graded.csv', index=False)
print(pd.crosstab(o.grp, o.cls).to_string()); print(pd.crosstab(o.src, o.cls).to_string()); print('done', flush=True)
