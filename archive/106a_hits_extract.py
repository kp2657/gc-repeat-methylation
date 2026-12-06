#!/usr/bin/env python3
"""106a: one sequential pass over the packed per-person CpG files; for every phased, TRGT-concordant person at every non-hit variable locus, store per-CpG long-minus-short methylation difference and the long/short coverage. Phasing in units (gap >= 3 units in both l1/l2 and TRGT; max/min of l1/l2 within one unit of TRGT long/short); l1/l2 only decide which haplotype is long. Output: outputs/cpg_all/paired_rows_hits/w<worker>_b<block>_c<chrom>.npy (+ phase.npz). Usage: python 106a_paired_extract.py NW"""
import os, sys, time, importlib.util, numpy as np, pandas as pd
from multiprocessing import Pool
H = os.path.expanduser('~') + '/'; D = os.path.dirname(os.path.abspath(__file__)) + '/'
NW = int(sys.argv[1]) if len(sys.argv) > 1 else 4; BLK = 250; GAPU = 3
sys.argv = ['x', '10', '1']
spec = importlib.util.spec_from_file_location('m103', D + '103_cpg_person_level_window_free.py')
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
PV = D + 'outputs/cpg_all/paired_rows_hits/'; os.makedirs(PV, exist_ok=True)
DTO = np.dtype([('k', 'i4'), ('p', 'i4'), ('pos', 'i4'), ('d', 'f4'), ('cl', 'i2'), ('cs', 'i2')])
def prep():
    f = PV + 'phase.npz'
    if os.path.exists(f): return
    g = m.setup(); pers = g['pers']; NPER = len(pers); rm = g['rowmap']; ok = rm >= 0; rmx = np.where(ok, rm, 0)
    L1 = np.load(H + 'cohort_v2/arrays_hp_len/l1.npy'); L2 = np.load(H + 'cohort_v2/arrays_hp_len/l2.npy')
    Lg = np.load(H + 'trgt_parsed/long_len_loci_major.npy'); Sh = np.load(H + 'trgt_parsed/short_len_loci_major.npy')
    hh = pd.read_csv(D + 'outputs/fig1/loci123.csv'); loci = np.array(sorted(int(x) for x in hh[hh.cls.isin(['step_off', 'graded'])].idx), dtype=np.int64); nl = len(loci)
    conc = np.zeros((nl, NPER), bool); lhap = np.zeros((nl, NPER), np.uint8); n0 = np.zeros(nl, np.int32); n1 = np.zeros(nl, np.int32)
    for k, j in enumerate(loci):
        ml = float(g['mlen'][j]); tol = max(ml, 2.0); gap = GAPU * ml
        a = np.where(ok, L1[rmx, j].astype(float), np.nan); b = np.where(ok, L2[rmx, j].astype(float), np.nan)
        Lb = np.asarray(Lg[j], float); Sb = np.asarray(Sh[j], float)
        fin = np.isfinite(a) & np.isfinite(b) & np.isfinite(Lb) & np.isfinite(Sb) & (a > 0) & (b > 0)
        ph0 = fin & (np.abs(a - b) >= gap) & (np.abs(Lb - Sb) >= gap)
        cc = ph0 & (np.abs(np.fmax(a, b) - np.fmax(Lb, Sb)) <= tol) & (np.abs(np.fmin(a, b) - np.fmin(Lb, Sb)) <= tol)
        conc[k] = cc; lhap[k] = np.where(a > b, 1, 2); n0[k] = ph0.sum(); n1[k] = cc.sum()
    np.savez(f, loci=loci, conc=conc, lhap=lhap, n0=n0, n1=n1); print('prep done', nl, int((n1 >= m.MINN).sum()), 'loci with >=MINN', flush=True)
def work(w):
    z = np.load(PV + 'phase.npz'); loci = z['loci']; conc = z['conc']; lhap = z['lhap']; n1 = z['n1']
    g = m.setup(); bed = g['bed']; pers = g['pers']; NPER = len(pers)
    bychr = {}
    for k, j in enumerate(loci):
        if n1[k] < m.MINN: continue
        c = m.CODE.get(bed[j][0])
        if c is None: continue
        s_, e_ = int(bed[j][1]), int(bed[j][2]); bychr.setdefault(c, []).append((k, s_ - m.W, e_ + m.W))
    for c in bychr: bychr[c].sort(key=lambda t: t[1])
    mine = list(range(w, NPER, NW)); blocks = [mine[i:i + BLK] for i in range(0, len(mine), BLK)]; t0 = time.time()
    for b, blk in enumerate(blocks):
        if os.path.exists(PV + 'w%d_b%d.done' % (w, b)): continue
        lists = {c: [] for c in bychr}
        for pi in blk:
            p = pers[pi]; fp = m.PK + '%d.npy' % p
            if not os.path.exists(fp): continue
            s = np.load(fp); off = np.load(m.PK + '%d.off.npy' % p)
            for c, lst in bychr.items():
                seg = s[int(off[c - 1]):int(off[c])]
                if len(seg) == 0: continue
                pos = seg['pos']
                if len(pos) > 1 and (np.diff(pos) < 0).any(): seg = seg[np.argsort(pos, kind='stable')]; pos = seg['pos']
                hp = seg['hap']; cvv = seg['cov']; nmm = seg['nmod']
                for k, a0, b0 in lst:
                    if not conc[k, pi]: continue
                    i0 = np.searchsorted(pos, a0, 'left'); i1 = np.searchsorted(pos, b0, 'right')
                    if i1 - i0 < 4: continue
                    h = hp[i0:i1]; p_ = pos[i0:i1]; L = h == lhap[k, pi]; S = ~L
                    x, il, is_ = np.intersect1d(p_[L], p_[S], assume_unique=True, return_indices=True)
                    if len(x) == 0: continue
                    cl = cvv[i0:i1][L][il].astype(np.float32); cs = cvv[i0:i1][S][is_].astype(np.float32); okc = (cl >= m.MINCOV) & (cs >= m.MINCOV)
                    if not okc.any(): continue
                    r = np.empty(int(okc.sum()), DTO); r['k'] = k; r['p'] = pi; r['pos'] = x[okc]
                    r['d'] = (nmm[i0:i1][L][il] / cl - nmm[i0:i1][S][is_] / cs)[okc]; r['cl'] = cl[okc]; r['cs'] = cs[okc]; lists[c].append(r)
        for c, L_ in lists.items():
            if L_: np.save(PV + 'w%d_b%d_c%d.npy' % (w, b, c), np.concatenate(L_))
        open(PV + 'w%d_b%d.done' % (w, b), 'w').write('ok')
        if w == 0: print('w0 block', b + 1, 'of', len(blocks), round(time.time() - t0), 's', flush=True)
    return w
if __name__ == '__main__':
    prep()
    with Pool(NW) as pool: print(pool.map(work, range(NW)))
    open(PV + 'DONE', 'w').write('ok')
