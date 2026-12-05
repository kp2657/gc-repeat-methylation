#!/usr/bin/env python3
"""108b: SuSiE-style joint fine-mapping per retained cross-fit locus. y = person pooled region-mean methylation over the called region (108a); candidates = repeat feature (long+short TRGT allele length, bp) plus common ACAF SNPs (MAF>=1%) within +-250 kb of the region; y, repeat and SNPs residualised on age, sex, PC1-16 and standardised; IBSS with L=5, prior variance chosen from a grid per effect, residual variance estimated; PIPs, 95% credible sets (purity >= 0.5). Usage: python 108b_susie_finemap.py NWORK | selftest | NWORK k1 k2 ..."""
import os, sys, json, glob, subprocess, importlib.util, numpy as np, pandas as pd
from scipy import stats
from scipy.special import logsumexp
H = os.path.expanduser('~') + '/'; D = os.path.dirname(os.path.abspath(__file__)) + '/'
OD = D + 'outputs/cpg_all/region_means_f3b/'; WD = H + 'tags_snp105/'; os.makedirs(WD, exist_ok=True); FD = D + 'outputs/cpg_all/susie_f3b/'; os.makedirs(FD, exist_ok=True)
PF = H + 'workspace/vwb-aou-datasets-controlled-v9/v9/wgs/short_read/snpindel/acaf_threshold/pgen/acaf_threshold.'
VG = np.array([0.005, 0.02, 0.05, 0.1, 0.2, 0.4, 0.8])
def susie(X, y, L=5, maxit=40):
    n, p = X.shape; d = (X ** 2).sum(0); alpha = np.full((L, p), 1.0 / p); mu = np.zeros((L, p)); mu2 = np.zeros((L, p)); act = np.zeros(L, bool)
    s2e = 1.0; Xb_l = np.zeros((L, n), np.float32); lp = -np.log(p)
    for it in range(maxit):
        old = alpha.copy()
        for l in range(L):
            r = y - (Xb_l.sum(0) - Xb_l[l]); bh = (X.T @ r) / d; s2 = s2e / d; z2 = bh ** 2 / s2
            best = 0.0; bV = 0.0; bl = None
            for V in VG:
                lbf = 0.5 * np.log(s2 / (s2 + V)) + 0.5 * z2 * V / (s2 + V); ll = logsumexp(lbf + lp)
                if ll > best: best, bV, bl = ll, V, lbf
            if bV == 0.0:
                alpha[l] = 1.0 / p; mu[l] = 0; mu2[l] = 0; act[l] = False; Xb_l[l] = 0
            else:
                w = bl + lp; w = np.exp(w - w.max()); alpha[l] = w / w.sum(); pv = 1.0 / (1.0 / s2 + 1.0 / bV); mu[l] = pv * bh / s2; mu2[l] = mu[l] ** 2 + pv; act[l] = True
                Xb_l[l] = X @ (alpha[l] * mu[l])
        Xb = Xb_l.sum(0); er2 = ((y - Xb) ** 2).sum() - (Xb_l.astype(np.float64) ** 2).sum() + ((alpha * mu2) @ d)[act].sum()
        s2e = max(er2 / n, 1e-6)
        if np.abs(alpha - old).max() < 1e-4: break
    pip = 1 - np.prod(1 - alpha[act], axis=0) if act.any() else np.zeros(p)
    sets = []
    for l in np.where(act)[0]:
        o = np.argsort(-alpha[l]); cs = o[:np.searchsorted(np.cumsum(alpha[l][o]), 0.95) + 1]
        if len(cs) > 1:
            sub = cs[:100]; C = np.abs(np.corrcoef(X[:, sub].T)); pur = C.min()
        else: pur = 1.0
        if pur >= 0.5: sets.append(cs)
    return pip, sets, act.sum()
def prep_resid(C, v):
    Q, _ = np.linalg.qr(C); return v - Q @ (Q.T @ v)
def setup():
    spec = importlib.util.spec_from_file_location('m103', D + '103_cpg_person_level_window_free.py'); sys.argv = ['x', '10', '1']
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); G = m.setup(); pers = np.asarray(G['pers']); NPER = len(pers)
    cv = pd.read_csv(D + 'outputs/fig1/person_covariates.csv'); assert len(cv) == NPER
    pc = pd.read_csv(H + 'ancestry_preds.tsv', sep=chr(9), usecols=['research_id', 'pca_features']).set_index('research_id'); PC = np.full((NPER, 16), np.nan)
    for i, p in enumerate(pers):
        if p in pc.index: PC[i] = json.loads(pc.pca_features[p])[:16]
    COV = np.column_stack([cv.age.astype(float).values, cv.male.astype(float).values, PC])
    kf = WD + 'keep.txt'
    if not os.path.exists(kf): open(kf, 'w').write('#IID' + chr(10) + chr(10).join(str(p) for p in pers) + chr(10))
    return pers, COV, kf
def load_y(k):
    fs = glob.glob(OD + 'w*_b*.npy'); out = []
    for f in fs:
        a = np.load(f); out.append(a[a['k'] == k])
    return np.concatenate(out)
def geno(k, c, lo, hi, kf, pers):
    out = WD + 'f%d' % k
    cmd = ['plink2', '--pfile', PF + 'chr%d' % c, '--chr', str(c), '--from-bp', str(max(int(lo) - 250000, 1)), '--to-bp', str(int(hi) + 250000), '--keep', kf, '--max-alleles', '2', '--maf', '0.01', '--export', 'A', '--memory', '5000', '--threads', '2', '--out', out]
    pr = subprocess.run(cmd, capture_output=True, text=True)
    if pr.returncode != 0 or not os.path.exists(out + '.raw'): return None, None, 'plink_fail'
    df = pd.read_csv(out + '.raw', sep=chr(9)); iid = df['IID'].values; snps = [x for x in df.columns if x not in ('FID', 'IID', 'PAT', 'MAT', 'SEX', 'PHENOTYPE')]
    Gm = df[snps].values.astype(np.float32); os.remove(out + '.raw')
    for ext in ('.log', '.raw.vars'):
        if os.path.exists(out + ext): os.remove(out + ext)
    idx = {int(p): i for i, p in enumerate(pers)}; rows = np.array([idx.get(int(x), -1) for x in iid]); full = np.full((len(pers), Gm.shape[1]), np.nan, np.float32); full[rows[rows >= 0]] = Gm[rows >= 0]
    return full, snps, ''
def one(k, t, pers, COV, kf, Lg, Sh, sim=None):
    r = t.iloc[k]; row = dict(k=k, idx=int(r.idx), grp=r.grp, chrom=r.chrom, lo=int(r.lo), hi=int(r.hi))
    cs = str(r.chrom)[3:]
    if not cs.isdigit(): row['note'] = 'nonautosome'; return row
    a = load_y(k); y = np.full(len(pers), np.nan); y[a['p']] = a['y']
    rep = np.asarray(Lg[int(r.idx)], float) + np.asarray(Sh[int(r.idx)], float)
    Gm, snps, note = geno(k, int(cs), r.lo, r.hi, kf, pers)
    if Gm is None: row['note'] = note; return row
    ok = np.isfinite(y) & np.isfinite(rep) & np.isfinite(COV).all(1) & (np.isfinite(Gm).mean(1) > 0.9)
    row['n'] = int(ok.sum())
    if ok.sum() < 500: row['note'] = 'few_persons'; return row
    Gs = Gm[ok]; cm = np.nanmean(Gs, 0); bad = ~np.isfinite(cm); Gs = np.where(np.isfinite(Gs), Gs, cm)
    C = np.column_stack([np.ones(ok.sum()), COV[ok]]); yy = y[ok]
    if sim is not None: yy = sim(Gs, rep[ok])
    keepc = (Gs.std(0) > 0) & ~bad; Gs = Gs[:, keepc]; pos_ids = np.array(snps)[keepc]
    X = np.column_stack([rep[ok], Gs]).astype(np.float64); X = np.apply_along_axis(lambda v: prep_resid(C, v), 0, X); yr = prep_resid(C, yy)
    sd = X.std(0); good = sd > 1e-8; X = X[:, good] / sd[good]; names = np.concatenate([['REPEAT'], pos_ids])[good]; yr = (yr - yr.mean()) / yr.std()
    if names[0] != 'REPEAT': row['note'] = 'repeat_constant'; return row
    row['nsnp'] = int(len(names) - 1)
    t_m = (X[:, 0] @ yr) / np.sqrt((1 - ((X[:, 0] @ yr) / len(yr)) ** 2) / (len(yr) - 2)) / len(yr); row['rep_marg_t'] = float(t_m); row['rep_marg_beta'] = float((X[:, 0] @ yr) / len(yr))
    pip, sets, nact = susie(X.astype(np.float32), yr.astype(np.float32))
    row['pip_rep'] = float(pip[0]); row['n_cs'] = len(sets); row['n_active'] = int(nact)
    inrep = [s for s in sets if 0 in s]; row['rep_in_cs'] = bool(inrep); row['rep_cs_size'] = int(min(len(s) for s in inrep)) if inrep else np.nan
    ts = 1 + np.argmax(pip[1:]); row['top_snp'] = str(names[ts]); row['top_pip'] = float(pip[ts]); row['r_rep_top'] = float(np.corrcoef(X[:, 0], X[:, ts])[0, 1])
    Z = np.column_stack([np.ones(len(yr)), X[:, ts], X[:, 0]]); b, *_ = np.linalg.lstsq(Z, yr, rcond=None); res = yr - Z @ b; se = np.sqrt((res @ res) / (len(yr) - 3) * np.linalg.inv(Z.T @ Z)[2, 2])
    row['rep_beta_cond_top'] = float(b[2]); row['rep_t_cond_top'] = float(b[2] / se); row['n_snp_pip05'] = int((pip[1:] > 0.5).sum()); row['sum_pip_snp'] = float(pip[1:].sum())
    return row
def worker(args):
    w, nw, ks = args; pers, COV, kf = setup(); t = pd.read_csv(OD + 'targets.csv')
    Lg = np.load(H + 'trgt_parsed/long_len_loci_major.npy', mmap_mode='r'); Sh = np.load(H + 'trgt_parsed/short_len_loci_major.npy', mmap_mode='r')
    fo = FD + 'susie_w%d.csv' % w; done = set(pd.read_csv(fo).k) if os.path.exists(fo) else set(); first = not os.path.exists(fo)
    for k in ks[w::nw]:
        if k in done: continue
        try: row = one(k, t, pers, COV, kf, Lg, Sh)
        except Exception as e: row = dict(k=k, note='err ' + str(e)[:120])
        pd.DataFrame([row]).to_csv(fo, mode='a', header=first, index=False); first = False
        print(w, k, row.get('note', ''), row.get('pip_rep'), flush=True)
if __name__ == '__main__':
    if sys.argv[1] == 'selftest':
        pers, COV, kf = setup(); t = pd.read_csv(OD + 'targets.csv'); Lg = np.load(H + 'trgt_parsed/long_len_loci_major.npy', mmap_mode='r'); Sh = np.load(H + 'trgt_parsed/short_len_loci_major.npy', mmap_mode='r')
        rng = np.random.default_rng(1); kk = int(sys.argv[2]) if len(sys.argv) > 2 else 0
        for name, f in (('null', lambda G, r: rng.standard_normal(len(r))), ('snp_causal', lambda G, r: 0.25 * (G[:, 200] - G[:, 200].mean()) / G[:, 200].std() + rng.standard_normal(len(r))), ('repeat_causal', lambda G, r: 0.25 * (r - r.mean()) / r.std() + rng.standard_normal(len(r)))):
            row = one(kk, t, pers, COV, kf, Lg, Sh, sim=f); print(name, {a: row.get(a) for a in ('n', 'nsnp', 'pip_rep', 'n_cs', 'top_snp', 'top_pip', 'rep_in_cs')}, flush=True)
    else:
        nw = int(sys.argv[1]); ks = [int(x) for x in sys.argv[2:]] or list(range(len(pd.read_csv(OD + 'targets.csv'))))
        from multiprocessing import Pool
        with Pool(nw) as pool: pool.map(worker, [(w, nw, ks) for w in range(nw)])
        open(FD + 'DONE', 'w').write('ok')
