#!/usr/bin/env python3
"""106b: per-chromosome paired window-free tests from the 106a rows. Per locus three CpG sets: all, flank (outside TRGT tract), tract (inside). Per-CpG t over persons of the long-minus-short difference, ACAT, sign-flip permutation, region = best run of same-sign BH q<0.05 CpGs; coverage balance = mean coverage on long vs short haplotype over the region. Usage: python 106b_paired_test.py NP NWORK [chr,chr,...]"""
import os, sys, glob, time, importlib.util, numpy as np, pandas as pd
from multiprocessing import Pool
D = os.path.dirname(os.path.abspath(__file__)) + '/'
NPERM = sys.argv[1] if len(sys.argv) > 1 else '300'; NWK = int(sys.argv[2]) if len(sys.argv) > 2 else 2; CHRARG = sys.argv[3] if len(sys.argv) > 3 else ''
sys.argv = ['x', NPERM, str(NWK)]
spec = importlib.util.spec_from_file_location('m103', D + '103_cpg_person_level_window_free.py')
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
PV = D + 'outputs/cpg_all/paired_rows_hits/'; RES = D + 'outputs/cpg_all/results_paired_v2_hits/'; os.makedirs(RES, exist_ok=True)
COLS = ['mode', 'sub', 'idx', 'chrom', 's', 'e', 'n_a', 'n_b', 'n_cpg', 'acat_stat', 'p_perm', 'n_perm', 'reg_start', 'reg_end', 'reg_ncpg', 'reg_delta', 'reg_dist', 'n_sig_cpg', 'cov_long', 'cov_short', 'n_phased', 'n_phased_conc']
def run_chrom(c):
    t0 = time.time(); z = np.load(PV + 'phase.npz'); loci = z['loci']; n0 = z['n0']; n1 = z['n1']
    g = m.setup(); bed = g['bed']
    fs = sorted(glob.glob(PV + 'w*_b*_c%d.npy' % c))
    if not fs: pd.DataFrame([], columns=COLS).to_csv(RES + 'chr%d.csv' % c, index=False); return c
    A = np.concatenate([np.load(f) for f in fs]); A = A[np.argsort(A['k'], kind='stable')]
    ks, st = np.unique(A['k'], return_index=True); en = np.append(st[1:], len(A)); rng = np.random.default_rng(2000 + c); out = []
    for q, (k, a, b) in enumerate(zip(ks, st, en)):
        j = int(loci[k]); s_, e_ = int(bed[j][1]), int(bed[j][2]); R = A[a:b]
        pp_ = np.unique(R['p'])
        if len(pp_) < m.MINN: continue
        if len(pp_) > m.CAPP: pp_ = np.sort(rng.choice(pp_, m.CAPP, replace=False)); R = R[np.isin(R['p'], pp_)]
        ap = np.unique(R['pos']); ri = np.searchsorted(pp_, R['p']); ci = np.searchsorted(ap, R['pos'])
        M = np.full((len(pp_), len(ap)), np.nan); CL = M.copy(); CS = M.copy(); M[ri, ci] = R['d']; CL[ri, ci] = R['cl']; CS[ri, ci] = R['cs']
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
            out.append(('paired', sub, j, bed[j][0], s_, e_, len(pp_), 0, int((~np.isnan(p0)).sum()), T0, pp, used) + tuple(reg) + (cl_m, cs_m, int(n0[k]), int(n1[k])))
        if (q + 1) % 200 == 0: print('chr', c, q + 1, 'of', len(ks), round(time.time() - t0), 's', flush=True)
    pd.DataFrame(out, columns=COLS).to_csv(RES + 'chr%d.csv' % c, index=False); print('chr', c, 'done', len(out), round(time.time() - t0), 's', flush=True); return c
if __name__ == '__main__':
    chrs = [int(x) for x in CHRARG.split(',')] if CHRARG else list(range(1, 25))
    with Pool(NWK, maxtasksperchild=1) as pool: print(pool.map(run_chrom, chrs, chunksize=1))
