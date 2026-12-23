#!/usr/bin/env python3
"""Stage 12b: per-locus methylation scan for Fig 2 (exposure = sum of allele lengths) or Fig 3 (long-allele length).
Fixed rules: flank CpGs only (F23_FLANK_ONLY=1); exposure and methylation residualised on intercept+age+sex+16 PCs+ancestry
(missing methylation imputed by ancestry mean before residualising, then zero); per-CpG score z = r*sqrt(n-2) on available persons;
window = shared rule (>=3 CpGs, gap 200 bp, max sum/sqrt(width), two-sided); permutation of the exposure residual
within ancestry strata, adaptive (stop at 10 exceedances, max 10,000), p=(exceed+1)/(n+1).
Env: F23_OUTLIER_ONLY=1 (Fig 3: outlier loci only), F23_SHIFT (negative control: use another locus exposure), F23_OUT, F23_EXPO (sum|long|short), F23_MAXPERM, F23_WORKERS, F23_ONLY. Writes F23_OUT/scan_EXPO/SET_CHROM.csv"""
import os, sys, numpy as np, pandas as pd, time
from multiprocessing import Pool
OUT = os.environ["F23_OUT"]; EXPO = os.environ.get("F23_EXPO", "sum"); OUTLIER_ONLY = os.environ.get("F23_OUTLIER_ONLY", "0") == "1"; SHIFT = int(os.environ.get("F23_SHIFT", "0")); MAXPERM = int(os.environ.get("F23_MAXPERM", "10000"))
RSTOP = 10; BATCH = 500; MINW = 3; GAP = 200; FLANK_ONLY = os.environ.get("F23_FLANK_ONLY", "1") == "1"
SD = OUT + "scan_" + EXPO + ("_shift%d" % SHIFT if SHIFT else "") + "/"; os.makedirs(SD, exist_ok=True)
def blocks(pos):
    br = np.where(np.diff(pos) > GAP)[0] + 1
    return list(zip(np.r_[0, br], np.r_[br, len(pos)]))
def win_stat_batch(S, pos):
    best = np.full(S.shape[0], -np.inf)
    for a, b in blocks(pos):
        m = b - a
        if m < MINW: continue
        cs = np.concatenate([np.zeros((S.shape[0], 1)), np.cumsum(S[:, a:b], axis=1)], axis=1)
        for w in range(MINW, m + 1):
            best = np.maximum(best, ((cs[:, w:] - cs[:, :-w]) / np.sqrt(w)).max(axis=1))
    return best
def win_obs(s, pos):
    best = (-np.inf, None)
    for a, b in blocks(pos):
        m = b - a
        if m < MINW: continue
        cs = np.r_[0, np.cumsum(s[a:b])]
        for w in range(MINW, m + 1):
            v = (cs[w:] - cs[:-w]) / np.sqrt(w); i = int(np.argmax(v))
            if v[i] > best[0]: best = (float(v[i]), (a + i, a + i + w - 1))
    return best
def resid(Y, Z):
    return Y - Z @ np.linalg.lstsq(Z, Y, rcond=None)[0]
def job(args):
    sname, chrom = args; t0 = time.time()
    z = np.load(OUT + "meth/" + sname + "_" + chrom + ".npz")
    bed = z["bed_idx"]; POS = z["pos"]; INT = z["intract"]; M = z["M"]
    mp = pd.read_csv(OUT + "locus_packed_map.csv"); row = {int(b): i for i, b in enumerate(mp["bed_idx"])}
    L = np.load(OUT + "len_" + EXPO + ".npy", mmap_mode="r")
    pers = pd.read_csv(OUT + "persons_analysis.csv"); pcs = np.load(OUT + "pcs.npy")
    anc = pers["anc"].values; ua = sorted(set(anc)); A = np.stack([(anc == u).astype(float) for u in ua[1:]], 1)
    cov = np.column_stack([np.ones(len(pers)), pers["age"].values, pers["male"].values, pcs, A]).astype(float)
    _xc=os.environ.get('F23_EXTRA_COV')
    if _xc:
        cov=np.column_stack([cov,np.load(OUT+_xc)])
    okc = np.isfinite(cov).all(1)
    rng = np.random.default_rng(sum(ord(c) for c in sname + chrom + EXPO))
    OUTL = dict(zip(mp["bed_idx"].astype(int), mp["outlier"].astype(bool)))
    rows = []
    for li in range(len(bed)):
        if OUTLIER_ONLY and not OUTL[int(bed[li])]: continue
        e0 = np.asarray(L[(row[int(bed[li])] + SHIFT) % L.shape[0]], dtype=float); k = (POS[li] >= 0)
        if FLANK_ONLY: k = k & (~INT[li])
        base = dict(bed_idx=int(bed[li]), chrom=chrom, packed_set=sname, n_cpg=int(k.sum()))
        use = okc & np.isfinite(e0)
        if k.sum() < MINW or use.sum() < 100:
            rows.append(dict(base, status="not_assessable", n_persons=int(use.sum()))); continue
        idx = np.where(use)[0]; pos = POS[li][k].astype(np.int64); o = np.argsort(pos); pos = pos[o]
        Mk = M[li][k][o][:, idx].T.astype(float)
        Zi = cov[idx]; e = resid(e0[idx][:, None], Zi)[:, 0]
        av = np.isfinite(Mk); a_i = anc[idx]
        Mf = Mk.copy()
        for u in ua:
            s = a_i == u
            if s.any():
                mu = np.nanmean(np.where(av[s], Mk[s], np.nan), axis=0); mu = np.where(np.isfinite(mu), mu, 0)
                Mf[s] = np.where(av[s], Mk[s], mu)
        R = resid(Mf, Zi); R = np.where(av, R, 0.0); Av = av.astype(float)
        n = Av.sum(0); R2 = (R ** 2).sum(0)
        def score(E):
            num = E @ R; den = np.sqrt(((E ** 2) @ Av) * R2)
            r = np.divide(num, den, out=np.zeros_like(num), where=den > 0)
            return r * np.sqrt(np.maximum(n - 2, 1))
        s_obs = score(e[None, :])[0]
        sp, ip = win_obs(s_obs, pos); sn, inn = win_obs(-s_obs, pos)
        if ip is None and inn is None:
            rows.append(dict(base, status="no_window", n_persons=len(idx))); continue
        if sp >= sn: stat, (i0, i1), sign = sp, ip, 1
        else: stat, (i0, i1), sign = sn, inn, -1
        groups = [np.where(a_i == u)[0] for u in ua if (a_i == u).sum() > 1]
        exceed = 0; nperm = 0
        while nperm < MAXPERM and exceed < RSTOP:
            B = min(BATCH, MAXPERM - nperm); E = np.tile(e, (B, 1))
            for g in groups:
                E[:, g] = e[g][np.argsort(rng.random((B, len(g))), axis=1)]
            S = score(E); st = np.maximum(win_stat_batch(S, pos), win_stat_batch(-S, pos))
            ex = np.cumsum(st >= stat - 1e-12)
            if exceed + ex[-1] >= RSTOP:
                j = int(np.argmax(exceed + ex >= RSTOP)); nperm += j + 1; exceed += int(ex[j]); break
            nperm += B; exceed += int(ex[-1])
        wm = np.nanmean(Mk[:, i0:i1 + 1], axis=1); okw = np.isfinite(wm)
        wr = resid(np.where(okw, wm, np.nanmean(wm))[:, None], Zi)[:, 0]
        eta2 = float(np.corrcoef(e[okw], wr[okw])[0, 1] ** 2) if okw.sum() > 10 else np.nan
        rows.append(dict(base, status="ok", n_persons=len(idx), stat=stat * sign, sign=sign, w_start=int(pos[i0]), w_end=int(pos[i1]), w_ncpg=i1 - i0 + 1,
                         exceed=exceed, nperm=nperm, p=(exceed + 1) / (nperm + 1), eta2=eta2, n_win_persons=int(okw.sum())))
    pd.DataFrame(rows).to_csv(SD + sname + "_" + chrom + ".csv", index=False)
    return sname + "_" + chrom, len(rows), round(time.time() - t0, 1)
if __name__ == "__main__":
    only = os.environ.get("F23_ONLY"); jobs = [(s, "chr%d" % c) for s in ["old", "new1", "new2"] for c in range(1, 23)]
    if only: jobs = [j for j in jobs if (j[0] + "_" + j[1]) in only.split(",")]
    jobs = [j for j in jobs if not os.path.exists(SD + j[0] + "_" + j[1] + ".csv")]
    jobs = [j for j in jobs if os.path.exists(OUT + "meth/" + j[0] + "_" + j[1] + ".npz")]
    with Pool(int(os.environ.get("F23_WORKERS", "8"))) as P:
        for r in P.imap_unordered(job, jobs): print(r, flush=True)
    print("SCAN DONE", flush=True)
