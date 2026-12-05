#!/usr/bin/env python3
"""103 (person-level, no haplotype ordering; patched copy of 101): outlier mode with person-level carrier (any TRGT allele >= threshold) vs non-carrier per-CpG test; includes the 32 outlier hits as positive controls. Original 101 doc: window-free per-locus tests on the full CpG-resolution fetch (all persons, all variable loci, +-1 kb), from the packed arrays in ~/cpg_packed.
Mode paired  (non-hit variable loci): per-CpG paired within-person long-minus-short methylation (phased |l1-l2|>=GAP units), t over persons; ACAT; sign-flip permutation.
Mode outlier (non-hit outlier-tested loci): per-CpG outlier haplotype of carriers vs pooled haplotypes of non-carriers, Welch; ACAT; label permutation within ancestry x sex x age-decade strata.
Regions: BH q<0.05 within locus, runs of consecutive same-sign CpGs (best run by sum |t|). Usage: python 101_cpg_all_window_free.py NP NWORK [chr,chr,...]  (chr codes 1-24, X=23)."""
import os, sys, time, numpy as np, pandas as pd, concurrent.futures as cf
from scipy import stats
H = os.path.expanduser('~') + '/'; P = os.path.dirname(os.path.abspath(__file__)) + '/'
PK = H + 'cpg_packed/'; RES = P + 'outputs/cpg_all/' + os.environ.get('RESDIR', 'results') + '/'; os.makedirs(RES, exist_ok=True)
GAP = int(os.environ.get('GAP', 3)); MINCOV = 3; MINN = 10; MING = 5; W = 1000; CAPP = 4000; CAPC = 3000; CAPK = 1500
NP = int(sys.argv[1]) if len(sys.argv) > 1 else 500; NWORK = int(sys.argv[2]) if len(sys.argv) > 2 else 12
CHRS = [int(x) for x in sys.argv[3].split(',')] if len(sys.argv) > 3 else list(range(1, 25))
CODE = {'chr%d' % i: i for i in range(1, 23)}; CODE['chrX'] = 23; CODE['chrY'] = 24
def setup():
    sys.path.insert(0, P); from config import IN, OUT, THRESH
    g = {'THRESH': THRESH}
    g['pers'] = [int(l.strip()) for l in open(H + 'trgt_parsed/persons.txt')]
    names = [l.strip() for l in open(H + 'cohort_v2/arrays/persons.txt')]; crow = {n: i for i, n in enumerate(names)}
    g['rowmap'] = np.array([crow.get(str(p), -1) for p in g['pers']])
    g['L1'] = np.load(H + 'cohort_v2/arrays_hp_len/l1.npy', mmap_mode='r'); g['L2'] = np.load(H + 'cohort_v2/arrays_hp_len/l2.npy', mmap_mode='r')
    g['Lg'] = np.load(H + 'trgt_parsed/long_len_loci_major.npy', mmap_mode='r'); g['Sh'] = np.load(H + 'trgt_parsed/short_len_loci_major.npy', mmap_mode='r')
    bed = [l.rstrip().split(chr(9)) for l in open(IN + 'trgt_v2/adv12034.trgt.bed')]; g['bed'] = bed
    g['mlen'] = np.array([len(b[3].split('MOTIFS=')[1].split(';')[0].split(',')[0]) for b in bed])
    cov = pd.read_csv(OUT + 'fig1/person_covariates.csv'); assert list(cov.person) == g['pers']
    g['st'] = pd.factorize(cov.anc.astype(str) + '|' + cov.male.astype(str) + '|' + (cov.age // 10).astype(str))[0]
    hits = pd.read_csv(OUT + 'fig1/loci123.csv'); hset = set(hits.idx); ohits = set(hits[hits.cls == 'outlier_hit'].idx)
    v = pd.read_csv(OUT + 'fig1/variable_repeat_flags.csv'); v = v[v.variable.astype(bool)]
    g['paired'] = [int(i) for i in v.bed_idx if int(i) not in hset]
    if os.environ.get('ONLY_PAIRED'): _o = set(int(x) for x in open(os.environ['ONLY_PAIRED']).read().split()); g['paired'] = [i for i in g['paired'] if i in _o]
    if os.environ.get('NO_OUTLIER'): g['outlier'] = []
    if os.environ.get('NO_PAIRED'): g['paired'] = []
    el = pd.read_csv(OUT + 'fig1/outlier_methylation_eligibility.csv'); g['el'] = el.set_index('idx')
    g['outlier'] = [int(i) for i in el[el.k_meth >= 5].idx]
    return g
def acat_rows(Pm):
    ok = ~np.isnan(Pm); n = ok.sum(1); X = np.tan((0.5 - np.clip(np.where(ok, Pm, 0.5), 1e-15, 1)) * np.pi) * ok
    with np.errstate(all='ignore'): r = X.sum(1) / n
    r[n < 3] = np.nan; return r
def bh(p):
    q = np.full(len(p), np.nan); ok = ~np.isnan(p); pv = p[ok]; o = np.argsort(pv)
    qq = np.minimum.accumulate((pv[o] * len(pv) / np.arange(1, len(pv) + 1))[::-1])[::-1]; tmp = np.empty(len(pv)); tmp[o] = np.minimum(qq, 1); q[ok] = tmp; return q
def region(p0, t0, d0, pos, s, e):
    q = bh(p0); sig = (q < 0.05) & ~np.isnan(q); sg = np.sign(d0); best = None; run = []
    def fl(run, best):
        if run:
            sc = float(np.sum(np.abs(t0[run])))
            if best is None or sc > best[0]: return (sc, run[0], run[-1], len(run), float(np.mean(d0[run])))
        return best
    for c in np.where(~np.isnan(p0))[0]:
        if sig[c] and (not run or sg[c] == sg[run[-1]]): run.append(c)
        else: best = fl(run, best); run = [c] if sig[c] else []
    best = fl(run, best)
    if best is None: return (np.nan,) * 5 + (int(sig.sum()),)
    rs, re_ = pos[best[1]], pos[best[2]]; dist = 0 if (re_ >= s and rs <= e) else min(abs(rs - e), abs(re_ - s)); return (rs, re_, best[3], best[4], dist, int(sig.sum()))
def paired_test(M, pos, s, e, rng):
    mk = ~np.isnan(M); n = mk.sum(0); k = n >= MINN
    if k.sum() < 3: return None
    Z = np.nan_to_num(M[:, k]); n = n[k]; pos = pos[k]
    with np.errstate(all='ignore'):
        m0 = Z.sum(0) / n; var = ((Z ** 2).sum(0) - n * m0 ** 2) / (n - 1); se = np.sqrt(var / n); t0 = m0 / se
    ok = np.isfinite(t0) & (se > 0)
    if ok.sum() < 3: return None
    p0 = np.where(ok, 2 * stats.t.sf(np.abs(np.where(ok, t0, 0)), n - 1), np.nan); T0 = acat_rows(p0[None, :])[0]
    ex = 0; used = 0
    while used < NP:
        nb = min(100, NP - used); G = rng.choice([-1.0, 1.0], size=(nb, len(Z)))
        with np.errstate(all='ignore'): tb = (G @ Z / n) / se
        pb = np.where(ok, 2 * stats.t.sf(np.abs(np.where(ok, tb, 0)), n - 1), np.nan); ex += int((acat_rows(pb) >= T0).sum()); used += nb
        if ex >= 30: break
    return (T0, (1 + ex) / (used + 1), used, p0, t0, m0, pos, len(Z))
def group_stats(Z, mk, Gm):
    Z2 = Z ** 2; mkf = mk.astype(float)
    na = Gm @ mkf; s1a = Gm @ Z; s2a = Gm @ Z2; nt = mkf.sum(0)[None, :]; s1t = Z.sum(0)[None, :]; s2t = Z2.sum(0)[None, :]
    nb = nt - na; s1b = s1t - s1a; s2b = s2t - s2a
    with np.errstate(all='ignore'):
        ma = s1a / na; mb = s1b / nb; va = (s2a - na * ma ** 2) / (na - 1); vb = (s2b - nb * mb ** 2) / (nb - 1)
        se2 = va / na + vb / nb; t = (ma - mb) / np.sqrt(se2); df = se2 ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
    ok = (na >= MING) & (nb >= MING) & np.isfinite(t) & np.isfinite(df)
    p = np.where(ok, 2 * stats.t.sf(np.abs(np.where(ok, t, 0)), np.maximum(np.where(ok, df, 1), 1)), np.nan); return p, t, ma - mb
def outlier_test(M, g, st, pos, s, e, rng):
    mk = ~np.isnan(M); Z = np.nan_to_num(M); p, t, d = group_stats(Z, mk, g[None, :].astype(float)); p0, t0, d0 = p[0], t[0], d[0]
    T0 = acat_rows(p0[None, :])[0]
    if np.isnan(T0): return None
    order0 = np.argsort(st, kind='stable'); ex = 0; used = 0
    while used < NP:
        nb = min(100, NP - used); Gm = np.empty((nb, len(g)))
        for b in range(nb):
            perm = np.lexsort((rng.random(len(g)), st)); gp = np.empty(len(g)); gp[order0] = g[perm]; Gm[b] = gp
        pb = group_stats(Z, mk, Gm)[0]; ex += int((acat_rows(pb) >= T0).sum()); used += nb
        if ex >= 30: break
    return (T0, (1 + ex) / (used + 1), used, p0, t0, d0, pos, len(g))
def thr_for(g, j):
    Lb = np.asarray(g['Lg'][j], float); Sb = np.asarray(g['Sh'][j], float); allb = np.concatenate([Lb, Sb]); allb = allb[np.isfinite(allb) & (allb > 0)]
    p90 = np.percentile(allb, 90); med = np.median(allb); u = np.unique(allb[allb > med]); thr = np.inf
    if g['el'].loc[j, 'ratio_rule']: thr = min(thr, g['THRESH'] * p90)
    if g['el'].loc[j, 'gap_rule'] and len(u) >= 2: v = np.concatenate([[med], u]); i = int(np.diff(v).argmax()); thr = min(thr, u[i])
    return thr, Lb, Sb
DTP = np.dtype([('chrom','i1'),('pos','i4'),('hap','i1'),('cov','i2'),('nmod','i2')])
def rd_slice(p, c):
    off = np.load(PK + '%d.off.npy' % p); n = int(off[c] - off[c - 1])
    if n <= 0: return np.zeros(0, DTP)
    with open(PK + '%d.npy' % p, 'rb') as fh:
        v = np.lib.format.read_magic(fh); np.lib.format.read_array_header_1_0(fh) if v == (1, 0) else np.lib.format.read_array_header_2_0(fh)
        h0 = fh.tell(); fh.seek(h0 + int(off[c - 1]) * DTP.itemsize)
        return np.fromfile(fh, dtype=DTP, count=n)
def run_chrom(c):
    t0 = time.time(); g = setup(); bed = g['bed']; pers = g['pers']
    P_, H_, C_, N_, B = [], [], [], [], [0]
    for p in pers:
        s = rd_slice(p, c)
        P_.append(s['pos']); H_.append(s['hap']); C_.append(s['cov']); N_.append(s['nmod']); B.append(B[-1] + len(s))
    pos = np.concatenate(P_); hap = np.concatenate(H_); cv = np.concatenate(C_); nm = np.concatenate(N_); B = np.array(B); del P_, H_, C_, N_
    def win(i, a0, b0):
        lo, hi = B[i], B[i + 1]; seg = pos[lo:hi]; return lo + np.searchsorted(seg, a0), lo + np.searchsorted(seg, b0, side='right')
    def build(rows):
        allpos = np.unique(np.concatenate([r[0] for r in rows])); M = np.full((len(rows), len(allpos)), np.nan)
        for k, (x, d) in enumerate(rows): M[k, np.searchsorted(allpos, x)] = d
        return M, allpos
    def phased(j):
        a = np.asarray(g['L1'][:, j], float); b = np.asarray(g['L2'][:, j], float); rm = g['rowmap']
        a = np.where(rm >= 0, a[np.where(rm >= 0, rm, 0)], np.nan); b = np.where(rm >= 0, b[np.where(rm >= 0, rm, 0)], np.nan)
        return a, b, (a > 0) & (b > 0) & (np.abs(a - b) >= GAP)
    rng = np.random.default_rng(1000 + c); out = []; cnt = 0
    for mode, lst in (('paired', g['paired']), ('outlier', g['outlier'])):
        for j in [j for j in lst if CODE.get(bed[j][0]) == c]:
            s_, e_ = int(bed[j][1]), int(bed[j][2]); a0, b0 = s_ - W, e_ + W; a, b, ph = phased(j); cnt += 1
            if mode == 'paired':
                idx = np.where(ph)[0]
                if len(idx) < MINN: continue
                if len(idx) > CAPP: idx = rng.choice(idx, CAPP, replace=False)
                rows = []
                for i in idx:
                    i0, i1 = win(i, a0, b0)
                    if i1 - i0 < 4: continue
                    h = hap[i0:i1]; p_ = pos[i0:i1]; lh = 1 if a[i] > b[i] else 2; L = h == lh; S = ~L
                    x, il, is_ = np.intersect1d(p_[L], p_[S], assume_unique=True, return_indices=True)
                    if len(x) == 0: continue
                    cl = cv[i0:i1][L][il]; cs = cv[i0:i1][S][is_]; okc = (cl >= MINCOV) & (cs >= MINCOV)
                    if okc.any(): rows.append((x[okc], (nm[i0:i1][L][il] / cl - nm[i0:i1][S][is_] / cs)[okc]))
                if len(rows) < MINN: continue
                M, ap = build(rows); r = paired_test(M, ap, s_, e_, rng)
                if r is None: continue
                T0, pp, used, p0, t0_, d0, pos_, n = r; nA = n; nB = 0
            else:
                thr, Lb, Sb = thr_for(g, j); T = thr / g['mlen'][j] - 1e-9
                big = (np.nan_to_num(Lb, nan=0) >= thr) | (np.nan_to_num(Sb, nan=0) >= thr); have = (np.nan_to_num(Lb, nan=0) > 0) | (np.nan_to_num(Sb, nan=0) > 0)
                car = np.where(big & have)[0]; con = np.where(~big & have)[0]
                if len(car) < MING or len(con) < MING: continue
                if len(car) > CAPK: car = rng.choice(car, CAPK, replace=False)
                if len(con) > CAPC: con = rng.choice(con, CAPC, replace=False)
                rows = []; grp = []; sti = []
                for i in car:
                    i0, i1 = win(i, a0, b0)
                    if i1 - i0 < 2: continue
                    u, inv = np.unique(pos[i0:i1], return_inverse=True); sc = np.bincount(inv, weights=cv[i0:i1]); sn = np.bincount(inv, weights=nm[i0:i1]); okc = sc >= MINCOV
                    if okc.any(): rows.append((u[okc], sn[okc] / sc[okc])); grp.append(1); sti.append(g['st'][i])
                for i in con:
                    i0, i1 = win(i, a0, b0)
                    if i1 - i0 < 2: continue
                    u, inv = np.unique(pos[i0:i1], return_inverse=True); sc = np.bincount(inv, weights=cv[i0:i1]); sn = np.bincount(inv, weights=nm[i0:i1]); okc = sc >= MINCOV
                    if okc.any(): rows.append((u[okc], sn[okc] / sc[okc])); grp.append(0); sti.append(g['st'][i])
                grp = np.array(grp); sti = np.array(sti)
                if grp.sum() < MING or (1 - grp).sum() < MING: continue
                M, ap = build(rows); r = outlier_test(M, grp, sti, ap, s_, e_, rng)
                if r is None: continue
                T0, pp, used, p0, t0_, d0, pos_, n = r; nA = int(grp.sum()); nB = int((1 - grp).sum())
            reg = region(p0, t0_, d0, pos_, s_, e_)
            out.append((mode, j, bed[j][0], s_, e_, nA, nB, int((~np.isnan(p0)).sum()), T0, pp, used) + reg)
            if cnt % 200 == 0: print('chr', c, mode, cnt, round(time.time() - t0), 's', flush=True)
    cols = ['mode', 'idx', 'chrom', 's', 'e', 'n_a', 'n_b', 'n_cpg', 'acat_stat', 'p_perm', 'n_perm', 'reg_start', 'reg_end', 'reg_ncpg', 'reg_delta', 'reg_dist', 'n_sig_cpg']
    pd.DataFrame(out, columns=cols).to_csv(RES + 'chr%d_W%d_INTERNAL.csv' % (c, W), index=False); return c, len(out), round(time.time() - t0)
if __name__ == '__main__':
    with cf.ProcessPoolExecutor(NWORK) as ex:
        for c, n, t in ex.map(run_chrom, CHRS): print('chrom', c, 'rows', n, 'sec', t, flush=True)
    print('done', flush=True)
