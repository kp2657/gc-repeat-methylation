#!/usr/bin/env python3
"""92: label-swap null for the CpG-resolution pilot; what would a 1 kb window screen miss?
Per (person, locus) the long/short haplotype labels are randomly swapped (NPERM times) to give a null for max |long-short| over CpGs."""
import os, sys, numpy as np, pandas as pd
H = os.path.expanduser('~') + '/'; P = os.path.dirname(os.path.abspath(__file__)) + '/'; O = P + 'outputs/cpg_pilot/'
GAP = 3; W = 2000; NPERM = int(sys.argv[1]) if len(sys.argv) > 1 else 20; MINP = 20
loci = pd.read_csv(P + 'outputs/fig1/loci123.csv').set_index('idx'); per = pd.read_csv(O + 'persons.csv')
names = [l.strip() for l in open(H + 'cohort_v2/arrays/persons.txt')]; row = {n: i for i, n in enumerate(names)}
L1 = np.load(H + 'cohort_v2/arrays_hp_len/l1.npy', mmap_mode='r'); L2 = np.load(H + 'cohort_v2/arrays_hp_len/l2.npy', mmap_mode='r')
cols = ['hap', 'chrom', 'start', 'end', 'mod', 'typ', 'cov', 'nmod', 'nun', 'disc']
acc = []
for p in per.person:
    f = O + 'raw/%d.tsv.gz' % p
    if not os.path.exists(f) or str(p) not in row: continue
    r = row[str(p)]; d = pd.read_csv(f, sep='\t', header=None, names=cols)
    for i, lc in loci.iterrows():
        a, b = float(L1[r, i]), float(L2[r, i])
        if not (a > 0 and b > 0 and abs(a - b) >= GAP): continue
        s = d[(d.chrom == lc.chrom) & (d.start >= lc.s - W) & (d.start <= lc.e + W)]
        if len(s) == 0: continue
        acc.append(pd.DataFrame({'idx': i, 'start': s.start.values, 'person': p, 'islong': (s.hap.values == (1 if a > b else 2)), 'cov': s['cov'].values, 'nmod': s.nmod.values}))
T = pd.concat(acc, ignore_index=True)
key = T.idx.astype(str) + '_' + T.person.astype(str); uk = key.unique(); kid = pd.Series(np.arange(len(uk)), index=uk)[key].values
def summarise(lab):
    g = T.assign(lab=lab).groupby(['idx', 'start', 'lab']).agg(cov=('cov', 'sum'), nmod=('nmod', 'sum'), n=('person', 'nunique')).reset_index()
    w = g.pivot_table(index=['idx', 'start'], columns='lab', values=['nmod', 'cov', 'n'], aggfunc='sum').dropna()
    w.columns = ['_'.join(map(str, c)) for c in w.columns]; w = w.reset_index()
    w['d'] = w.nmod_True / w.cov_True - w.nmod_False / w.cov_False
    return w[(w.n_True > MINP) & (w.n_False > MINP)]
obs = summarise(T.islong.values)
rng = np.random.default_rng(7); null = []
for k in range(NPERM):
    flip = rng.random(len(uk)) < 0.5
    w = summarise(np.where(flip[kid], ~T.islong.values, T.islong.values))
    null.append(w.groupby('idx').d.apply(lambda s: s.abs().max()))
N = pd.concat(null, axis=1)
rows = []
for i, d in obs.groupby('idx'):
    if len(d) < 5: continue
    c = loci.loc[i]; m = d.loc[d.d.abs().idxmax()]
    rel = m.start - c.s if m.start < c.s else (m.start - c.e if m.start > c.e else 0)
    inwin = d[(d.start >= c.s - 1000) & (d.start <= c.e + 1000)]
    def dl(x): return x.nmod_True.sum() / x.cov_True.sum() - x.nmod_False.sum() / x.cov_False.sum() if len(x) >= 3 else np.nan
    win = dl(inwin); Lw = dl(inwin[inwin.start < c.s]); Rw = dl(inwin[inwin.start > c.e])
    nl = N.loc[i].dropna() if i in N.index else pd.Series(dtype=float)
    thr = nl.max() if len(nl) else np.nan
    rows.append((i, c.cls, len(d), d.d.abs().max(), thr, rel, win, Lw, Rw, len(inwin)))
R = pd.DataFrame(rows, columns=['idx', 'cls', 'n_cpg', 'maxabs', 'null_max', 'peak_rel_bp', 'win', 'winL', 'winR', 'n_cpg_win'])
R['beyond_null'] = R.maxabs > R.null_max
R.to_csv(O + 'cpg_vs_window_null.csv', index=False)
print('perm', NPERM, '| loci tested', len(R), '| median null max by class:', R.groupby('cls').null_max.median().round(3).to_dict())
b = R[R.beyond_null]; print('beyond null (p<~1/%d): %d loci' % (NPERM + 1, len(b)), b.cls.value_counts().to_dict())
miss = b[(b.win.abs() < 0.05) | b.win.isna()]; print('  of which 1 kb window |delta|<0.05 (would be missed):', len(miss), miss.cls.value_counts().to_dict())
print('  window|delta|>=0.05 and caught:', int(((b.win.abs() >= 0.05)).sum()))
bins = pd.cut(miss.peak_rel_bp.abs(), [-1, 0, 250, 500, 1000, 2001], labels=['inside', '<=250', '250-500', '500-1000', '1000-2000']); print('  peak distance from repeat (missed):', bins.value_counts().to_dict())
canc = miss[(miss.winL.abs() >= 0.05) & (miss.winR.abs() >= 0.05) & (np.sign(miss.winL) != np.sign(miss.winR))]; print('  missed with opposite-sign left/right windows (cancellation):', len(canc))
print('  missed with <10 CpGs in the 1 kb window (sparse):', int((miss.n_cpg_win < 10).sum()))
