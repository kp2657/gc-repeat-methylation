#!/usr/bin/env python3
"""91: pool pilot per-CpG methylation by position for the long vs short haplotype (123 loci).
Phase: cohort_v2 arrays_hp_len l1/l2 = scanner HP1/HP2 read length per person x locus (persons order in cohort_v2/arrays/persons.txt).
A locus is phased in a person if both lengths > 0 and |l1-l2| >= GAP. Output (aggregate, per locus x CpG x label): outputs/cpg_pilot/cpg_long_short.csv"""
import os, numpy as np, pandas as pd
H = os.path.expanduser('~') + '/'; P = os.path.dirname(os.path.abspath(__file__)) + '/'; O = P + 'outputs/cpg_pilot/'
GAP = 3; W = 2000
loci = pd.read_csv(P + 'outputs/fig1/loci123.csv'); per = pd.read_csv(O + 'persons.csv')
names = [l.strip() for l in open(H + 'cohort_v2/arrays/persons.txt')]; row = {n: i for i, n in enumerate(names)}
L1 = np.load(H + 'cohort_v2/arrays_hp_len/l1.npy', mmap_mode='r'); L2 = np.load(H + 'cohort_v2/arrays_hp_len/l2.npy', mmap_mode='r')
cols = ['hap', 'chrom', 'start', 'end', 'mod', 'typ', 'cov', 'nmod', 'nun', 'disc']
acc = []; phased = {int(i): 0 for i in loci.idx}; npers = 0
for p in per.person:
    f = O + 'raw/%d.tsv.gz' % p
    if not os.path.exists(f) or str(p) not in row: continue
    npers += 1; r = row[str(p)]
    d = pd.read_csv(f, sep='\t', header=None, names=cols)
    for lc in loci.itertuples():
        a, b = float(L1[r, lc.idx]), float(L2[r, lc.idx])
        if not (a > 0 and b > 0 and abs(a - b) >= GAP): continue
        longhap = 1 if a > b else 2
        s = d[(d.chrom == lc.chrom) & (d.start >= lc.s - W) & (d.start <= lc.e + W)]
        if len(s) == 0: continue
        phased[lc.idx] += 1
        s = s.assign(idx=lc.idx, label=np.where(s.hap == longhap, 'long', 'short'), person=p)
        acc.append(s[['idx', 'start', 'label', 'cov', 'nmod', 'person']])
A = pd.concat(acc)
g = A.groupby(['idx', 'start', 'label']).agg(cov=('cov', 'sum'), nmod=('nmod', 'sum'), n=('person', 'nunique')).reset_index()
g['meth'] = g.nmod / g['cov']
g.to_csv(O + 'cpg_long_short.csv', index=False)
ph = pd.Series(phased)
print('persons read', npers, '| loci with any phased person', int((ph > 0).sum()), '| phased persons per locus min/median/max', int(ph.min()), int(ph.median()), int(ph.max()))
print('CpG positions per locus (median)', int(g.groupby('idx').start.nunique().median()), '| rows', len(g))
