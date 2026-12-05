#!/usr/bin/env python3
"""108d: permuted-repeat null for the 108c multi-coding SuSiE. At a random set of loci, the person order of the TRGT long/short allele lengths is shuffled (one permutation per locus), breaking the repeat-methylation and repeat-SNP association, then the identical 108c pipeline is run. Reports how often the repeat is called (sum PIP > 0.5). Usage: python 108d_susie_permnull.py NWORK k1 k2 ..."""
import os, sys, importlib.util, numpy as np, pandas as pd
spec = importlib.util.spec_from_file_location('s108c', os.path.dirname(os.path.abspath(__file__)) + '/108c_susie_step_feature.py'); C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)
S = C.S; FD3 = S.D + 'outputs/cpg_all/susie_permnull/'; os.makedirs(FD3, exist_ok=True)
class Perm:
    def __init__(self, A): self.A = A
    def __getitem__(self, j):
        v = np.asarray(self.A[j], float); rng = np.random.default_rng(1000 + int(j)); return v[rng.permutation(len(v))]
def worker(args):
    w, nw, ks = args; pers, COV, kf = S.setup(); t = pd.read_csv(S.OD + 'targets.csv')
    Lg = Perm(np.load(S.H + 'trgt_parsed/long_len_loci_major.npy', mmap_mode='r')); Sh = Perm(np.load(S.H + 'trgt_parsed/short_len_loci_major.npy', mmap_mode='r'))
    fo = FD3 + 'perm_w%d.csv' % w; done = set(pd.read_csv(fo).k) if os.path.exists(fo) else set(); first = not os.path.exists(fo)
    for k in ks[w::nw]:
        if k in done: continue
        try: row = C.one(k, t, pers, COV, kf, Lg, Sh)
        except Exception as e: row = dict(k=k, note='err ' + str(e)[:120])
        pd.DataFrame([row]).to_csv(fo, mode='a', header=first, index=False); first = False
        print(w, k, row.get('note', ''), row.get('pip_rep'), flush=True)
if __name__ == '__main__':
    nw = int(S.sys.argv0[1]); ks = [int(x) for x in S.sys.argv0[2:]]
    from multiprocessing import Pool
    with Pool(nw) as pool: pool.map(worker, [(w, nw, ks) for w in range(nw)])
    open(FD3 + 'DONE', 'w').write('ok')
