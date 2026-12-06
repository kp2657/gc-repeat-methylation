#!/usr/bin/env python3
"""108c: SuSiE rerun with several repeat codings. Reuses 108b functions. Repeat candidates: summed allele length, long allele length, and indicators long allele >= 50/75/90/95th percentile of the fit persons (kept if 20 <= carriers <= n-20, duplicates dropped). PIP_rep = sum of PIPs over repeat features (capped at 1); rep_in_cs = any credible set containing a repeat feature; top SNP = best non-repeat variable. Usage: python 108c_susie_step_feature.py NWORK k1 k2 ..."""
import os, sys, importlib.util, numpy as np, pandas as pd
spec = importlib.util.spec_from_file_location('s108b', os.path.dirname(os.path.abspath(__file__)) + '/138b_susie_finemap.py'); S = importlib.util.module_from_spec(spec); sys.argv0 = sys.argv; spec.loader.exec_module(S)
FD2 = S.D + 'outputs/cpg_all/susie138_step/'; os.makedirs(FD2, exist_ok=True)
def one(k, t, pers, COV, kf, Lg, Sh):
    r = t.iloc[k]; row = dict(k=k, idx=int(r.idx), grp=r.grp, chrom=r.chrom, lo=int(r.lo), hi=int(r.hi)); cs = str(r.chrom)[3:]
    if not cs.isdigit(): row['note'] = 'nonautosome'; return row
    a = S.load_y(k); y = np.full(len(pers), np.nan); y[a['p']] = a['y']
    Lv = np.asarray(Lg[int(r.idx)], float); Sv = np.asarray(Sh[int(r.idx)], float)
    Gm, snps, note = S.geno(k, int(cs), r.lo, r.hi, kf, pers)
    if Gm is None: row['note'] = note; return row
    ok = np.isfinite(y) & np.isfinite(Lv) & np.isfinite(Sv) & np.isfinite(COV).all(1) & (np.isfinite(Gm).mean(1) > 0.9); row['n'] = int(ok.sum())
    if ok.sum() < 500: row['note'] = 'few_persons'; return row
    Gs = Gm[ok]; cm = np.nanmean(Gs, 0); bad = ~np.isfinite(cm); Gs = np.where(np.isfinite(Gs), Gs, cm)
    C = np.column_stack([np.ones(ok.sum()), COV[ok]]); yy = y[ok]
    keepc = (Gs.std(0) > 0) & ~bad; Gs = Gs[:, keepc]; sn = np.array(snps)[keepc]
    lv = Lv[ok]; fe = [(Lv + Sv)[ok], lv]; fn = ['REP_sum', 'REP_long']
    for q in (50, 75, 90, 95, 99):
        th = np.percentile(lv, q); f = (lv >= th).astype(float); nc = int(f.sum())
        if 20 <= nc <= len(f) - 20 and not any(np.array_equal(f, g) for g in fe): fe.append(f); fn.append('REP_ge%d' % q)
    nf = len(fn); X = np.column_stack(fe + [Gs]).astype(np.float64); X = np.apply_along_axis(lambda v: S.prep_resid(C, v), 0, X); yr = S.prep_resid(C, yy)
    sd = X.std(0); good = sd > 1e-8; names = np.concatenate([fn, sn])[good]; X = X[:, good] / sd[good]; yr = (yr - yr.mean()) / yr.std()
    nf = int(sum(str(x).startswith('REP_') for x in names)); row['n_rep_feat'] = nf; row['nsnp'] = int(len(names) - nf)
    if nf == 0: row['note'] = 'repeat_constant'; return row
    pip, sets, nact = S.susie(X.astype(np.float32), yr.astype(np.float32))
    row['pip_rep'] = float(min(1.0, pip[:nf].sum())); row['rep_feat'] = str(names[int(np.argmax(pip[:nf]))]); row['rep_feat_pip'] = float(pip[:nf].max())
    inrep = [s for s in sets if (np.asarray(s) < nf).any()]; row['rep_in_cs'] = bool(inrep); row['n_cs'] = len(sets)
    ts = nf + int(np.argmax(pip[nf:])); row['top_snp'] = str(names[ts]); row['top_pip'] = float(pip[ts]); row['n_snp_pip05'] = int((pip[nf:] > 0.5).sum())
    row['r_rep_top'] = float(max(abs(np.corrcoef(X[:, j], X[:, ts])[0, 1]) for j in range(nf)))
    return row
def worker(args):
    w, nw, ks = args; pers, COV, kf = S.setup(); t = pd.read_csv(S.OD + 'targets.csv')
    Lg = np.load(S.H + 'trgt_parsed/long_len_loci_major.npy', mmap_mode='r'); Sh = np.load(S.H + 'trgt_parsed/short_len_loci_major.npy', mmap_mode='r')
    fo = FD2 + 'step_w%d.csv' % w; done = set(pd.read_csv(fo).k) if os.path.exists(fo) else set(); first = not os.path.exists(fo)
    for k in ks[w::nw]:
        if k in done: continue
        try: row = one(k, t, pers, COV, kf, Lg, Sh)
        except Exception as e: row = dict(k=k, note='err ' + str(e)[:120])
        pd.DataFrame([row]).to_csv(fo, mode='a', header=first, index=False); first = False
        print(w, k, row.get('note', ''), row.get('pip_rep'), row.get('rep_feat'), flush=True)
if __name__ == '__main__':
    nw = int(sys.argv0[1]); ks = [int(x) for x in sys.argv0[2:]]
    from multiprocessing import Pool
    with Pool(nw) as pool: pool.map(worker, [(w, nw, ks) for w in range(nw)])
    open(FD2 + 'DONE', 'w').write('ok')
