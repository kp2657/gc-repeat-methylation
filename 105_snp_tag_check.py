#!/usr/bin/env python3
"""105: SNP-tag check of replicated undercall candidates. Per locus: ACAF common SNPs (MAF>=1%) +-250 kb in all long-read persons with short-read WGS; region = full-cohort region from person_level_all; y = person region-mean methylation. Tests: carrier effect (OLS, age, male, ancestry dummies, PC1-16) after adjusting for (a) top carrier-correlated SNP(s), (b) top mQTL SNP(s) from non-carriers, (c) a ridge SNP-predicted methylation trained on non-carriers only (cross-fit). Usage: python 105_snp_tag_check.py NWORK [idx]"""
import os, sys, glob, json, subprocess, importlib.util, time, warnings, numpy as np, pandas as pd
from multiprocessing import Pool
from scipy import stats
warnings.filterwarnings('ignore')
H = os.path.expanduser('~') + '/'; D = os.path.dirname(os.path.abspath(__file__)) + '/'
OUT = D + 'outputs/cpg_all/'; CR = OUT + 'cand_rows/'; W = H + 'tags_snp105/'; os.makedirs(W, exist_ok=True)
PF = H + 'workspace/vwb-aou-datasets-controlled-v9/v9/wgs/short_read/snpindel/acaf_threshold/pgen/acaf_threshold.'
NW = int(sys.argv[1]) if len(sys.argv) > 1 else 3; ONLY = [int(x) for x in sys.argv[2:]]
sys.argv = ['x', '10', '1']
def ols(y, X):
    ok = np.isfinite(y) & np.isfinite(X).all(1); y = y[ok]; X = X[ok]
    if len(y) < X.shape[1] + 10: return np.nan, np.nan
    b, *_ = np.linalg.lstsq(X, y, rcond=None); r = y - X @ b; dfree = len(y) - X.shape[1]
    cov = (r @ r) / dfree * np.linalg.pinv(X.T @ X); t = b[-1] / np.sqrt(cov[-1, -1]); return b[-1], 2 * stats.t.sf(abs(t), dfree)
def work(jlist):
    from sklearn.linear_model import RidgeCV
    spec = importlib.util.spec_from_file_location('m103', D + '103_cpg_person_level_window_free.py')
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    G = m.setup(); pers = G['pers']; NPER = len(pers)
    cv = pd.read_csv(OUT + '../fig1/person_covariates.csv'); anc = cv.anc.astype(str).values; male = cv.male.astype(float).values; age = cv.age.astype(float).values
    pc = pd.read_csv(H + 'ancestry_preds.tsv', sep=chr(9), usecols=['research_id', 'pca_features']).set_index('research_id')
    PC = np.full((NPER, 16), np.nan)
    for i, p in enumerate(pers):
        if p in pc.index: PC[i] = json.loads(pc.pca_features[p])[:16]
    okcov = np.isfinite(PC).all(1) & np.isfinite(age) & np.isfinite(male)
    X0 = np.column_stack([np.ones(NPER), age, male, pd.get_dummies(pd.Series(anc), drop_first=True).astype(float).values, PC])
    kf = W + 'keep.txt'
    if not os.path.exists(kf): open(kf, 'w').write('#IID' + chr(10) + chr(10).join(str(p) for p in pers) + chr(10))
    sel = pd.read_csv(CR + 'selection.csv').set_index('idx'); pl = pd.read_csv(OUT + 'person_level_all_INTERNAL.csv').set_index('idx')
    rowmap = pd.Series(np.arange(NPER), index=pers); rows = []
    for j in jlist:
        t0 = time.time(); r = sel.loc[j]; c = int(r.code); row = dict(idx=j, chrom=r.chrom)
        if c > 22: row['note'] = 'chrX_skip'; rows.append(row); continue
        rs, re_ = int(pl.loc[j, 'reg_start']), int(pl.loc[j, 'reg_end']); row['reg_start'] = rs; row['reg_end'] = re_
        a = np.concatenate([np.load(f) for f in glob.glob(CR + 's*_%d.npy' % j)]); u = np.unique(a['pos']); col = np.searchsorted(u, a['pos'])
        inreg = (u >= rs) & (u <= re_); M = np.full((NPER, len(u)), np.nan, np.float32); g = a['cov'] >= 3; M[a['p'][g], col[g]] = a['nm'][g] / a['cov'][g]
        ym = M[:, inreg]; y = np.where(np.isfinite(ym).mean(1) >= 0.5, np.nanmean(ym, 1), np.nan); row['reg_ncpg'] = int(inreg.sum())
        thr, Lb, Sb = m.thr_for(G, j); mx = np.fmax(Lb, Sb); have0 = np.isfinite(mx) & (mx > 0) & okcov & np.isfinite(y)
        out = W + 'g%d' % j
        cmd = ['plink2', '--pfile', PF + 'chr%d' % c, '--chr', str(c), '--from-bp', str(max(int(r.s) - 250000, 1)), '--to-bp', str(int(r.e) + 250000), '--keep', kf, '--max-alleles', '2', '--maf', '0.01', '--export', 'A', '--memory', '4000', '--threads', '2', '--out', out]
        pr = subprocess.run(cmd, capture_output=True, text=True)
        if pr.returncode != 0 or not os.path.exists(out + '.raw'): row['note'] = 'plink_fail ' + (pr.stdout + pr.stderr)[-200:].replace(chr(10), ' '); rows.append(row); continue
        df = pd.read_csv(out + '.raw', sep=chr(9)); snps = [x for x in df.columns if x not in ('FID', 'IID', 'PAT', 'MAT', 'SEX', 'PHENOTYPE')]
        Gm = np.full((NPER, len(snps)), np.nan, np.float32); Gm[rowmap[df.IID.values].values] = df[snps].values.astype(np.float32); os.remove(out + '.raw')
        hasg = np.isfinite(Gm).mean(1) > 0.5; have = have0 & hasg; big = have & (mx >= thr); ctl = have & ~big
        mu = np.nanmean(Gm, 0); Gm = np.where(np.isfinite(Gm), Gm, mu); keepv = Gm.std(0) > 0; Gm = Gm[:, keepv]; snps = [s for s, k in zip(snps, keepv) if k]
        row.update(n_snp=len(snps), n_car=int(big.sum()), n_ctl=int(ctl.sum()))
        bX = lambda ex: np.column_stack([X0] + ([ex] if ex is not None else []) + [big.astype(float)])
        h = np.where(have)[0]
        b0, p0 = ols(y[h], bX(None)[h]); row.update(beta_base=b0, p_base=p0)
        z = (Gm - Gm.mean(0)) / Gm.std(0); cc = (z[h] * (big[h] - big[h].mean())[:, None]).mean(0) / big[h].std()
        o = np.argsort(-np.abs(cc)); row.update(max_r2_tag=float(cc[o[0]] ** 2), top_tag=snps[o[0]])
        for k in (1, 10):
            bb, pp = ols(y[h], bX(Gm[:, o[:k]])[h]); row['beta_tag%d' % k] = bb; row['p_tag%d' % k] = pp
        nc = np.where(ctl)[0]; Q, _ = np.linalg.qr(X0[nc]); yr = y[nc] - Q @ (Q.T @ y[nc]); zr = z[nc] - Q @ (Q.T @ z[nc])
        tq = (zr * yr[:, None]).mean(0) / (zr.std(0) * yr.std() + 1e-12) * np.sqrt(len(nc) - 20); oq = np.argsort(-np.abs(tq))
        row.update(mqtl_top_t=float(tq[oq[0]]), mqtl_top=snps[oq[0]])
        for k in (1, 5):
            bb, pp = ols(y[h], bX(Gm[:, oq[:k]])[h]); row['beta_mq%d' % k] = bb; row['p_mq%d' % k] = pp
        K = min(300, len(snps)); top = oq[:K]; Zs = z[:, top]; res_all = np.full(NPER, np.nan)
        bX0, *_ = np.linalg.lstsq(X0[nc], y[nc], rcond=None); res_all[h] = y[h] - X0[h] @ bX0
        yhat = np.full(NPER, np.nan); folds = np.arange(len(nc)) % 5; rng = np.random.default_rng(7); rng.shuffle(folds)
        for f in range(5):
            tr = nc[folds != f]; te = nc[folds == f]; mdl = RidgeCV(alphas=[1e2, 1e3, 1e4, 1e5]).fit(Zs[tr], res_all[tr]); yhat[te] = mdl.predict(Zs[te])
        mdl = RidgeCV(alphas=[1e2, 1e3, 1e4, 1e5]).fit(Zs[nc], res_all[nc]); cr = np.where(big)[0]; yhat[cr] = mdl.predict(Zs[cr])
        row['ridge_r2_oof'] = float(1 - np.nansum((res_all[nc] - yhat[nc]) ** 2) / np.nansum((res_all[nc] - res_all[nc].mean()) ** 2))
        row['pred_shift'] = float(np.nanmean(yhat[cr]) - np.nanmean(yhat[nc])); row['obs_shift'] = float(np.nanmean(res_all[cr]) - np.nanmean(res_all[nc]))
        ya = y - np.where(np.isfinite(yhat), yhat, np.nan); bb, pp = ols(ya[h], bX(None)[h]); row.update(beta_ridge=bb, p_ridge=pp)
        eu = h[anc[h] == 'eur']; bb, pp = ols(y[eu], bX(None)[eu]); row.update(beta_eur=bb, p_eur=pp, n_car_eur=int(big[eu].sum()))
        row['sec'] = round(time.time() - t0); rows.append(row); print('locus', j, 'done', row['sec'], flush=True)
    return rows
if __name__ == '__main__':
    ids = ONLY or [int(x) for x in pd.read_csv(OUT + 'replicated_undercall_candidates_INTERNAL.csv').idx]
    chunks = [ids[k::NW] for k in range(NW)] if len(ids) > 1 else [ids]
    with Pool(len(chunks)) as pool: res = pool.map(work, chunks)
    f = OUT + ('snp_tag_check_INTERNAL.csv' if not ONLY else 'snp_tag_check_test_INTERNAL.csv'); pd.DataFrame([r for rs in res for r in rs]).to_csv(f, index=False); print('done', f)
