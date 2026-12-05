#!/usr/bin/env python3
"""73: ancestry-stratified paired test on the 336 repeat-supported primary loci. For each locus the called region (targets.csv lo..hi, flank CpGs only) is fixed; person-level region mean of long-minus-short (>=50% of region CpGs observed) is tested per ancestry group (one-sample t, n>=10) and pooled; inverse-variance meta over groups. Output outputs/cpg_all/ancestry_paired_ld780_INTERNAL.csv. Usage: python 73_ancestry_paired.py NWORK"""
import os, sys, glob, importlib.util, numpy as np, pandas as pd
from multiprocessing import Pool
from scipy import stats
D = os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); os.chdir(D); X = D + 'outputs/cpg_all/'
NWK = int(sys.argv[1]) if len(sys.argv) > 1 else 6
_ld=pd.read_csv(D+'outputs/run_2026-12-01/fig2_final_ld_INTERNAL.csv'); _rg=pd.read_csv(D+'outputs/run_2026-12-01/regshape226_merged_INTERNAL.csv')[['idx','lo','hi']]
_la=set(map(int,np.load(X+'paired_rows/phase.npz')['loci'])); _lb=set(map(int,np.load(X+'paired_rows_hits/phase.npz')['loci']))
tg=_ld.merge(_rg,on='idx'); tg['grp']=['hit' if int(i) in _lb else ('nonhit' if int(i) in _la else 'none') for i in tg.idx]; tg=tg[tg.grp!='none'].copy(); tg['k']=range(len(tg))
print('loci to test',len(tg),tg.grp.value_counts().to_dict(),flush=True)
sys.argv = ['x', '10', '1']
spec = importlib.util.spec_from_file_location('m103', D + '103_cpg_person_level_window_free.py'); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
G = m.setup(); pers = np.asarray(G['pers']); bed = G['bed']
cand = glob.glob(os.path.expanduser('~/workspace/vwb-aou-datasets-controlled-v9/v9/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv'))
ap = pd.read_csv(cand[0], sep=chr(9), usecols=['research_id', 'ancestry_pred']).set_index('research_id').ancestry_pred
anc = np.array([ap.get(p, 'NA') for p in pers]); GR = ['afr', 'amr', 'eas', 'eur', 'sas']
print('ancestry counts', pd.Series(anc).value_counts().to_dict(), flush=True)
def chrnum(s):
    s = str(s).replace('chr', ''); return {'X': 23, 'Y': 24}.get(s, None) or int(s)
tg['c'] = [chrnum(bed[int(i)][0]) for i in tg.idx]
def one(y, mask):
    z = y[mask]; z = z[np.isfinite(z)]
    if len(z) < 10: return np.nan, np.nan, np.nan, len(z)
    t, p = stats.ttest_1samp(z, 0.0); return float(z.mean()), float(z.std(ddof=1) / np.sqrt(len(z))), float(p), len(z)
def task(a):
    grp, c = a; PV = X + ('paired_rows_hits/' if grp == 'hit' else 'paired_rows/'); z = np.load(PV + 'phase.npz'); loci = z['loci']
    fs = sorted(glob.glob(PV + 'w*_b*_c%d.npy' % c)); T = tg[(tg.grp == grp) & (tg.c == c)]
    if not fs or not len(T): return []
    A = np.concatenate([np.load(f) for f in fs]); out = []
    for _, r in T.iterrows():
        j = int(r.idx); kk = np.where(loci == j)[0]
        if len(kk) == 0: continue
        R = A[A['k'] == kk[0]]; s_, e_ = int(bed[j][1]), int(bed[j][2])
        R = R[((R['pos'] < s_) | (R['pos'] > e_)) & (R['pos'] >= r.lo) & (R['pos'] <= r.hi)]
        if len(R) == 0: continue
        ap_ = np.unique(R['pos']); pp_ = np.unique(R['p']); M = np.full((len(pp_), len(ap_)), np.nan)
        M[np.searchsorted(pp_, R['p']), np.searchsorted(ap_, R['pos'])] = R['d']
        y = np.where(np.isfinite(M).mean(1) >= 0.5, np.nanmean(M, 1), np.nan); an = anc[pp_.astype(int)]
        row = dict(idx=j, k=int(r.k), grp=grp, ncpg=len(ap_)); b, se, p, n = one(y, np.ones(len(y), bool)); row.update(beta_all=b, se_all=se, p_all=p, n_all=n)
        bs, ws = [], []
        for g_ in GR:
            b, se, p, n = one(y, an == g_); row.update({'beta_' + g_: b, 'se_' + g_: se, 'p_' + g_: p, 'n_' + g_: n})
            if np.isfinite(b) and se > 0: bs.append(b); ws.append(1 / se ** 2)
        if bs:
            bs = np.array(bs); ws = np.array(ws); bm = float((bs * ws).sum() / ws.sum()); sm = float(1 / np.sqrt(ws.sum())); row.update(beta_meta=bm, se_meta=sm, p_meta=float(2 * stats.norm.sf(abs(bm / sm))), n_groups=len(bs))
        out.append(row)
    print('grp', grp, 'chr', c, 'loci', len(out), flush=True); return out
if __name__ == '__main__':
    jobs = sorted(set(zip(tg.grp, tg.c)))
    with Pool(NWK, maxtasksperchild=1) as pool: res = pool.map(task, jobs, chunksize=1)
    d = pd.DataFrame([r for rr in res for r in rr]); d.to_csv(X + 'ancestry_paired_ld780_INTERNAL.csv', index=False); print('done', len(d), flush=True)
