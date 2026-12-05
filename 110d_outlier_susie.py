#!/usr/bin/env python3
"""110d: SuSiE fine-mapping of window-free outlier cross-fit calls. Reuses 108b (source patched): y = person-level methylation over the called region (outlier_rows, cov>=3, >=50% of region CpGs), repeat feature = carrier indicator (TRGT allele >= outlier threshold), candidates = ACAF common SNPs +-250 kb. Usage: python 110d_outlier_susie.py NWORK"""
import os, sys, glob, importlib.util, numpy as np, pandas as pd
D = os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); os.chdir(D); X = D + 'outputs/cpg_all/'
NWK = int(sys.argv[1]) if len(sys.argv) > 1 else 3
src = open(D + '108b_susie_finemap.py').read()
a1 = "a = load_y(k); y = np.full(len(pers), np.nan); y[a['p']] = a['y']"; a2 = "rep = np.asarray(Lg[int(r.idx)], float) + np.asarray(Sh[int(r.idx)], float)"
assert a1 in src and a2 in src
src = src.replace(a1, "y = YF(r)").replace(a2, "rep = RF(r)")
ns = {'__name__': 'susie_mod', '__file__': D + '108b_susie_finemap.py'}; exec(compile(src, '108b_patched', 'exec'), ns)
sys.argv = ['x', '10', '1']
spec = importlib.util.spec_from_file_location('m103', D + '103_cpg_person_level_window_free.py'); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
G = m.setup(); pers_all = np.asarray(G['pers'])
def YF(r):
    fs = glob.glob(X + 'outlier_rows/s*_%d.npy' % int(r.idx)); y = np.full(len(pers_all), np.nan)
    if not fs: return y
    a = np.concatenate([np.load(f) for f in fs]); s = (a['pos'] >= r.lo) & (a['pos'] <= r.hi); a = a[s]
    if len(a) == 0: return y
    npos = len(np.unique(a['pos'])); g = a['cov'] >= 3; p = a['p'][g]; v = a['nm'][g] / a['cov'][g]
    cnt = np.bincount(p, minlength=len(pers_all)); sm = np.bincount(p, weights=v, minlength=len(pers_all))
    ok = cnt >= 0.5 * npos; y[ok] = sm[ok] / cnt[ok]; return y
def RF(r):
    thr, Lb, Sb = m.thr_for(G, int(r.idx)); mx = np.fmax(Lb, Sb); have = np.isfinite(mx) & (mx > 0)
    return np.where(have, (mx >= thr).astype(float), np.nan)
ns['YF'] = YF; ns['RF'] = RF
calls = pd.read_csv(X + 'outlier_crossfit_calls_INTERNAL.csv'); c = calls[calls.cf_call].reset_index(drop=True)
t = pd.DataFrame(dict(idx=c.idx.astype(int), grp=c.grp, chrom=[str(m.__dict__.get('CHR', {}).get(i, '')) for i in c.idx] if False else c.get('chrom', ''), lo=c.lo.astype(int), hi=c.hi.astype(int)))
if 'chrom' not in c.columns or t.chrom.eq('').all():
    sel = pd.read_csv(X + 'outlier_rows/selection.csv').set_index('idx'); t['chrom'] = [sel.loc[int(i), 'chrom'] for i in t.idx]
print('calls to fine-map', len(t), flush=True)
def work(w):
    pers, COV, kf = ns['setup'](); Lg = Sh = None; out = []
    for k in range(w, len(t), NWK):
        try: row = ns['one'](k, t, pers, COV, kf, Lg, Sh)
        except Exception as e: row = dict(k=k, idx=int(t.idx[k]), note='err ' + str(e)[:150])
        out.append(row); print(w, k, row.get('note', ''), row.get('pip_rep'), flush=True)
    return out
if __name__ == '__main__':
    from multiprocessing import Pool
    with Pool(NWK) as pool: res = pool.map(work, range(NWK))
    d = pd.DataFrame([r for rr in res for r in rr]); d['cls'] = np.where(d.pip_rep > 0.95, 'repeat', 'other'); d.to_csv(X + 'susie_outlier_INTERNAL.csv', index=False)
    print('done', len(d), 'repeat PIP>0.95', int((d.pip_rep > 0.95).sum()), flush=True)
