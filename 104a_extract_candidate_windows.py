#!/usr/bin/env python3
"""104a: one sequential pass over packed per-person CpG files; extract person-level (both haps summed) CpG rows within +-1 kb of candidate, positive-control and negative-control loci. Usage: python 104a_extract_candidate_windows.py NW"""
import os, sys, time, importlib.util, numpy as np, pandas as pd
from multiprocessing import Pool
H = os.path.expanduser('~') + '/'; D = os.path.dirname(os.path.abspath(__file__)) + '/'
OUT = D + 'outputs/cpg_all/'; CR = OUT + 'cand_rows/'; os.makedirs(CR, exist_ok=True)
NW = int(sys.argv[1]) if len(sys.argv) > 1 else 4
sys.argv = ['x', '10', '1']
spec = importlib.util.spec_from_file_location('m103', D + '103_cpg_person_level_window_free.py')
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
def chr_code(x):
    x = str(x)
    return m.CODE.get(x, m.CODE.get('chr' + x))
def build_sel():
    f = CR + 'selection.csv'
    if os.path.exists(f): return pd.read_csv(f)
    d = pd.read_csv(OUT + 'person_level_all_INTERNAL.csv'); hit = d.hit.astype(bool)
    c = d[(~hit) & (d.q < 0.1) & (d.reg_delta.abs() >= 0.05)].assign(grp='cand')
    p = d[hit & (d.q < 0.1)].assign(grp='pos')
    n = d[(~hit) & (d.q >= 0.5)]; n = n.sample(min(200, len(n)), random_state=7).assign(grp='neg')
    s = pd.concat([c, p, n]).drop_duplicates('idx')
    s['code'] = [chr_code(x) for x in s.chrom]; s['a'] = s.s - 1000; s['b'] = s.e + 1000
    s = s[['idx', 'grp', 'chrom', 'code', 's', 'e', 'a', 'b']].reset_index(drop=True); s.to_csv(f, index=False); return s
DT = np.dtype([('p', 'i4'), ('pos', 'i4'), ('cov', 'i2'), ('nm', 'i2')])
def work(k):
    sel = build_sel(); pers = [int(l) for l in open(H + 'trgt_parsed/persons.txt')]
    res = {int(i): [] for i in sel.idx}; bychr = {int(c): g for c, g in sel.groupby('code')}
    t0 = time.time(); n = 0
    for pi in range(k, len(pers), NW):
        p = pers[pi]
        if not os.path.exists(m.PK + '%d.npy' % p): continue
        for c, g in bychr.items():
            s = m.rd_slice(p, c)
            if len(s) == 0: continue
            pos = s['pos']
            if len(pos) > 1 and (np.diff(pos) < 0).any():
                o = np.argsort(pos, kind='stable'); s = s[o]; pos = s['pos']
            for r in g.itertuples():
                lo = np.searchsorted(pos, r.a, 'left'); hi = np.searchsorted(pos, r.b, 'right')
                if hi <= lo: continue
                seg = s[lo:hi]; u, inv = np.unique(seg['pos'], return_inverse=True)
                cv = np.bincount(inv, seg['cov'].astype(np.int64)); nm = np.bincount(inv, seg['nmod'].astype(np.int64))
                res[int(r.idx)].append((pi, u.astype(np.int32), cv.astype(np.int16), nm.astype(np.int16)))
        n += 1
        if k == 0 and n % 200 == 0: print('w0 persons', n, 'of ~', len(pers) // NW, 'elapsed', round(time.time() - t0), flush=True)
    for j, L in res.items():
        if not L: continue
        a = np.zeros(sum(len(x[1]) for x in L), DT); o = 0
        for pi, u, cv, nm in L:
            a['p'][o:o + len(u)] = pi; a['pos'][o:o + len(u)] = u; a['cov'][o:o + len(u)] = cv; a['nm'][o:o + len(u)] = nm; o += len(u)
        np.save(CR + 's%d_%d.npy' % (k, j), a)
    print('worker', k, 'done', round(time.time() - t0), flush=True); return k
if __name__ == '__main__':
    s = build_sel(); print(s.grp.value_counts().to_dict(), flush=True)
    with Pool(NW) as pool: print(pool.map(work, range(NW)))
    open(CR + 'DONE', 'w').write('ok')
