#!/usr/bin/env python3
"""108a: person-level region-mean methylation (both haplotypes pooled) over the called region of each retained cross-fit locus (balanced, >=5 CpGs per half, both directions same sign, p<0.05, |shift|>=0.05). One sequential pass over ~/cpg_packed. Region = union of the AB and BA called regions. y = sum(nmod)/sum(cov) over CpG-haplotype rows in the region, kept if total cov >= 10. Output: outputs/cpg_all/region_means_f2/targets.csv and w<w>_b<b>.npy with dtype [k,p,y,n,nc] (k = target row, p = person index in g['pers']). Usage: python 108a_region_means.py NW"""
import os, sys, time, importlib.util, numpy as np, pandas as pd
from multiprocessing import Pool
D = os.path.dirname(os.path.abspath(__file__)) + '/'
NW = int(sys.argv[1]) if len(sys.argv) > 1 else 4; BLK = 250
TAG = os.environ.get('TAG', '')   # suffix for added-locus runs (e.g. _add7062); glob w*_b*.npy in 108b4 still picks them up
ONLYK = set(int(x) for x in os.environ.get('ONLYK', '').split(',') if x)   # restrict to these target rows
sys.argv = ['x', '6', '1']
spec = importlib.util.spec_from_file_location('m103', D + '103_cpg_person_level_window_free.py')
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
OD = D + 'outputs/cpg_all/region_means_f2/'; os.makedirs(OD, exist_ok=True)
DT = np.dtype([('k', 'i4'), ('p', 'i4'), ('y', 'f4'), ('n', 'i4'), ('nc', 'i2')])
def targets():
    f = OD + 'targets.csv'
    if os.path.exists(f): return pd.read_csv(f)
    out = []
    for grp, fn in (('nonhit', 'crossfit_nonhits_bal_INTERNAL.csv'), ('hit', 'crossfit_hits_bal_INTERNAL.csv')):
        t = pd.read_csv(D + 'outputs/cpg_all/' + fn)
        c = (t.AB_same == True) & (t.BA_same == True) & (t.AB_p < 0.05) & (t.BA_p < 0.05) & (t.AB_beta.abs() >= 0.05) & (t.BA_beta.abs() >= 0.05) & (t.AB_ncpg >= 5) & (t.BA_ncpg >= 5) & (t.balanced == True)
        t = t[c].copy(); t['grp'] = grp; out.append(t)
    t = pd.concat(out, ignore_index=True)
    t['lo'] = t[['AB_start', 'BA_start']].min(axis=1); t['hi'] = t[['AB_end', 'BA_end']].max(axis=1)
    t = t[['idx', 'grp', 'chrom', 'lo', 'hi', 'beta']].reset_index(drop=True); t.to_csv(f, index=False); return t
def work(w):
    assert os.path.isdir(m.PK) and len(os.listdir(m.PK))>1000, 'PK empty or missing: '+m.PK
    t = targets(); g = m.setup(); bed = g['bed']; pers = g['pers']; NPER = len(pers)
    bychr = {}
    for k, r in enumerate(t.itertuples()):
        c = m.CODE.get(bed[int(r.idx)][0])
        if c is None: continue
        if ONLYK and k not in ONLYK: continue
        bychr.setdefault(c, []).append((k, int(r.lo), int(r.hi)))
    mine = list(range(w, NPER, NW)); blocks = [mine[i:i + BLK] for i in range(0, len(mine), BLK)]; t0 = time.time()
    for b, blk in enumerate(blocks):
        if os.path.exists(OD + 'w%d_b%d%s.done' % (w, b, TAG)): continue
        rows = []
        for pi in blk:
            p = pers[pi]; fp = m.PK + '%d.npy' % p
            if not os.path.exists(fp): continue
            s = np.load(fp); off = np.load(m.PK + '%d.off.npy' % p)
            for c, lst in bychr.items():
                seg = s[int(off[c - 1]):int(off[c])]
                if len(seg) == 0: continue
                pos = seg['pos']
                if len(pos) > 1 and (np.diff(pos) < 0).any(): seg = seg[np.argsort(pos, kind='stable')]; pos = seg['pos']
                cv = seg['cov'].astype(np.int64); nm = seg['nmod'].astype(np.int64)
                for k, a0, b0 in lst:
                    i0 = np.searchsorted(pos, a0, 'left'); i1 = np.searchsorted(pos, b0, 'right')
                    if i1 - i0 < 1: continue
                    tc = cv[i0:i1].sum()
                    if tc < 10: continue
                    rows.append((k, pi, nm[i0:i1].sum() / tc, tc, i1 - i0))
        if rows: np.save(OD + 'w%d_b%d%s.npy' % (w, b, TAG), np.array(rows, dtype=DT))
        open(OD + 'w%d_b%d%s.done' % (w, b, TAG), 'w').write('ok')
        if w == 0: print('w0 block', b + 1, 'of', len(blocks), round(time.time() - t0), 's', flush=True)
    return w
if __name__ == '__main__':
    t = targets(); print('targets', len(t), t.grp.value_counts().to_dict(), flush=True)
    with Pool(NW) as pool: print(pool.map(work, range(NW)))
    open(OD + 'DONE', 'w').write('ok')
