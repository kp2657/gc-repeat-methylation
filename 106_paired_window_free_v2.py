#!/usr/bin/env python3
"""106: corrected paired window-free test on all non-hit variable loci (replaces the paired mode of 101/103). Fixes: phasing gap and concordance are in units (bp / motif length) using TRGT lengths, with read-based l1/l2 used only to say which haplotype is long, and only where max(l1,l2) and min(l1,l2) agree with TRGT long/short within one unit. Tests three CpG sets per locus: all, flank (outside the TRGT tract), tract (inside). Adds coverage balance (mean coverage on long vs short haplotype in the called region). Usage: python 106_paired_window_free_v2.py NP NWORK [chr,chr,...]"""
import os, sys, time, importlib.util, numpy as np, pandas as pd
from multiprocessing import Pool
D = os.path.dirname(os.path.abspath(__file__)) + '/'
NPERM = sys.argv[1] if len(sys.argv) > 1 else '300'; NWK = int(sys.argv[2]) if len(sys.argv) > 2 else 2
CHRARG = sys.argv[3] if len(sys.argv) > 3 else ''
sys.argv = ['x', NPERM, str(NWK)]
spec = importlib.util.spec_from_file_location('m103', D + '103_cpg_person_level_window_free.py')
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
RES = D + 'outputs/cpg_all/results_paired_v2/'; os.makedirs(RES, exist_ok=True)
GAPU = 3
COLS = ['mode', 'sub', 'idx', 'chrom', 's', 'e', 'n_a', 'n_b', 'n_cpg', 'acat_stat', 'p_perm', 'n_perm', 'reg_start', 'reg_end', 'reg_ncpg', 'reg_delta', 'reg_dist', 'n_sig_cpg', 'cov_long', 'cov_short', 'n_phased', 'n_phased_conc']
def run_chrom(c):
    t0 = time.time(); g = m.setup(); bed = g['bed']; pers = g['pers']; rm = g['rowmap']; ok = rm >= 0; rmx = np.where(ok, rm, 0)
    P_, H_, C_, N_, B = [], [], [], [], [0]
    for p in pers:
        s = m.rd_slice(p, c); P_.append(s['pos']); H_.append(s['hap']); C_.append(s['cov']); N_.append(s['nmod']); B.append(B[-1] + len(s))
    pos = np.concatenate(P_); hap = np.concatenate(H_); cv = np.concatenate(C_); nm = np.concatenate(N_); B = np.array(B); del P_, H_, C_, N_
    def win(i, a0, b0):
        lo, hi = B[i], B[i + 1]; seg = pos[lo:hi]; return lo + np.searchsorted(seg, a0), lo + np.searchsorted(seg, b0, side='right')
    rng = np.random.default_rng(2000 + c); out = []; cnt = 0
    for j in [j for j in g['paired'] if m.CODE.get(bed[j][0]) == c]:
        s_, e_ = int(bed[j][1]), int(bed[j][2]); a0, b0 = s_ - m.W, e_ + m.W; cnt += 1; ml = float(g['mlen'][j])
        a = np.where(ok, np.asarray(g['L1'][:, j], float)[rmx], np.nan); b = np.where(ok, np.asarray(g['L2'][:, j], float)[rmx], np.nan)
        Lb = np.asarray(g['Lg'][j], float); Sb = np.asarray(g['Sh'][j], float); fin = np.isfinite(a) & np.isfinite(b) & np.isfinite(Lb) & np.isfinite(Sb) & (a > 0) & (b > 0)
        tol = max(ml, 2.0); gap = GAPU * ml
        ph0 = fin & (np.abs(a - b) >= gap) & (np.abs(Lb - Sb) >= gap)
        conc = ph0 & (np.abs(np.fmax(a, b) - np.fmax(Lb, Sb)) <= tol) & (np.abs(np.fmin(a, b) - np.fmin(Lb, Sb)) <= tol)
        idx = np.where(conc)[0]; n0 = int(ph0.sum()); n1 = len(idx)
        if n1 < m.MINN: continue
        if n1 > m.CAPP: idx = rng.choice(idx, m.CAPP, replace=False)
        rows = []
        for i in idx:
            i0, i1 = win(i, a0, b0)
            if i1 - i0 < 4: continue
            h = hap[i0:i1]; p_ = pos[i0:i1]; lh = 1 if a[i] > b[i] else 2; L = h == lh; S = ~L
            x, il, is_ = np.intersect1d(p_[L], p_[S], assume_unique=True, return_indices=True)
            if len(x) == 0: continue
            cl = cv[i0:i1][L][il].astype(float); cs = cv[i0:i1][S][is_].astype(float); okc = (cl >= m.MINCOV) & (cs >= m.MINCOV)
            if okc.any(): rows.append((x[okc], (nm[i0:i1][L][il] / cl - nm[i0:i1][S][is_] / cs)[okc], cl[okc], cs[okc]))
        if len(rows) < m.MINN: continue
        ap = np.unique(np.concatenate([r[0] for r in rows])); M = np.full((len(rows), len(ap)), np.nan); CL = M.copy(); CS = M.copy()
        for k, (x, d, cl, cs) in enumerate(rows): ii = np.searchsorted(ap, x); M[k, ii] = d; CL[k, ii] = cl; CS[k, ii] = cs
        intr = (ap >= s_) & (ap <= e_)
        for sub, mask in (('all', np.ones(len(ap), bool)), ('flank', ~intr), ('tract', intr)):
            if mask.sum() < 3: continue
            r = m.paired_test(M[:, mask], ap[mask], s_, e_, rng)
            if r is None: continue
            T0, pp, used, p0, t0_, d0, pos_, n = r; reg = m.region(p0, t0_, d0, pos_, s_, e_)
            cl_m = cs_m = np.nan
            if reg[0] is not None and not (isinstance(reg[0], float) and np.isnan(reg[0])):
                sel = (ap >= reg[0]) & (ap <= reg[1]) & mask
                if sel.any(): cl_m = float(np.nanmean(CL[:, sel])); cs_m = float(np.nanmean(CS[:, sel]))
            out.append(('paired', sub, j, bed[j][0], s_, e_, len(rows), 0, int((~np.isnan(p0)).sum()), T0, pp, used) + tuple(reg) + (cl_m, cs_m, n0, n1))
        if cnt % 200 == 0: print('chr', c, cnt, round(time.time() - t0), 's', flush=True)
    pd.DataFrame(out, columns=COLS).to_csv(RES + 'chr%d.csv' % c, index=False); print('chr', c, 'done', len(out), round(time.time() - t0), 's', flush=True); return c
if __name__ == '__main__':
    chrs = [int(x) for x in CHRARG.split(',')] if CHRARG else list(range(1, 25))
    with Pool(NWK, maxtasksperchild=1) as pool: print(pool.map(run_chrom, chrs, chunksize=1))
