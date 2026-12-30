#!/usr/bin/env python3
"""Fig 3 stage 12e: length-threshold scan INSIDE the Fig 2 CpG-window procedure (primary Fig 3 test).
Per outlier locus: exposure = binary indicator that the person carries a read-resolved allele >= cutoff t (len_f3mx.npy), for candidate cutoffs t
at or above the 90th percentile of person-max lengths, >=MINA persons at or above t. For each t the exposure is residualised (intercept+age+sex+16 PCs+ancestry)
and scored with the same flank-CpG window statistic as 12b (z=r*sqrt(n-2), >=3 CpGs, gap 200 bp, max sum/sqrt(width), two-sided).
Locus statistic = max over t and windows. Null: permute person lengths within ancestry, rebuild all cutoff exposures, recompute the max over t and windows
(adaptive: stop at 10 exceedances, max F23_MAXPERM). Reports the chosen cutoff t* (argmax) so 12c/13 can run on the fixed binary exposure (stage 44d).
Env: F23_OUT, F23_EXPO (f3tw), F23_OUTLIER_ONLY (1), F23_MAXPERM, F23_WORKERS, F23_ONLY, F3_NCUT (15), F3_MINA (3), F23_SRC. Writes F23_OUT/scan_f3tw/SET_CHROM.csv"""
import os, sys, numpy as np, pandas as pd, time, importlib
from multiprocessing import Pool
SRC = os.environ.get("F23_SRC", "/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/repro_repo/fig23")
sys.path.insert(0, SRC)
B = importlib.import_module("12b_methylation_scan")
OUT, SD, MAXPERM, RSTOP, MINW = B.OUT, B.SD, B.MAXPERM, B.RSTOP, B.MINW
BATCH = 200; NCUT = int(os.environ.get("F3_NCUT", 15)); MINA = int(os.environ.get("F3_MINA", 3)); MAXFRAC = float(os.environ.get("F3_MAXFRAC", 1.0))  # new rule: F3_MAXFRAC=0.10 keeps cutoffs in the tail (at most 10% of persons exposed; ties at the common length cannot qualify)
def cutoffs(v):
    p90 = np.percentile(v, float(os.environ.get("F3_PCT", 90))); u = np.unique(v[v >= p90])
    u = np.array([x for x in u if (v >= x).sum() >= MINA and (v < x).sum() >= MINA and (v >= x).sum() <= MAXFRAC * len(v)])
    if len(u) > NCUT: u = u[np.unique(np.round(np.linspace(0, len(u) - 1, NCUT)).astype(int))]
    return u
def job(args):
    sname, chrom = args; t0 = time.time()
    z = np.load(OUT + "meth/" + sname + "_" + chrom + ".npz")
    bed = z["bed_idx"]; POS = z["pos"]; INT = z["intract"]; M = z["M"]
    mp = pd.read_csv(OUT + "locus_packed_map.csv"); row = {int(b): i for i, b in enumerate(mp["bed_idx"])}
    L = np.load(OUT + "len_f3mx.npy", mmap_mode="r")
    pers = pd.read_csv(OUT + "persons_analysis.csv"); pcs = np.load(OUT + "pcs.npy")
    anc = pers["anc"].values; ua = sorted(set(anc)); A = np.stack([(anc == u).astype(float) for u in ua[1:]], 1)
    cov = np.column_stack([np.ones(len(pers)), pers["age"].values, pers["male"].values, pcs, A]).astype(float)
    okc = np.isfinite(cov).all(1)
    rng = np.random.default_rng(sum(ord(c) for c in sname + chrom + "f3tw"))
    OUTL = dict(zip(mp["bed_idx"].astype(int), mp["outlier"].astype(bool)))
    rows = []
    for li in range(len(bed)):
        if B.OUTLIER_ONLY and not OUTL[int(bed[li])]: continue
        e0 = np.asarray(L[row[int(bed[li])]], dtype=float); k = (POS[li] > 0)
        if B.FLANK_ONLY: k = k & (~INT[li])
        base = dict(bed_idx=int(bed[li]), chrom=chrom, packed_set=sname, n_cpg=int(k.sum()))
        use = okc & np.isfinite(e0)
        if k.sum() < MINW or use.sum() < 100:
            rows.append(dict(base, status="not_assessable", n_persons=int(use.sum()))); continue
        idx = np.where(use)[0]; pos = POS[li][k].astype(np.int64); o = np.argsort(pos); pos = pos[o]
        Mk = M[li][k][o][:, idx].T.astype(float); Zi = cov[idx]; v = e0[idx]
        cuts = cutoffs(v)
        if len(cuts) == 0:
            rows.append(dict(base, status="no_cutoff", n_persons=len(idx))); continue
        Q = np.linalg.qr(Zi)[0]
        def res(E): return E - (E @ Q) @ Q.T
        av = np.isfinite(Mk); a_i = anc[idx]; Mf = Mk.copy()
        for u in ua:
            s = a_i == u
            if s.any():
                mu = np.nanmean(np.where(av[s], Mk[s], np.nan), axis=0); mu = np.where(np.isfinite(mu), mu, 0)
                Mf[s] = np.where(av[s], Mk[s], mu)
        R = B.resid(Mf, Zi); R = np.where(av, R, 0.0); Av = av.astype(float); n = Av.sum(0); R2 = (R ** 2).sum(0)
        def score(E):
            num = E @ R; den = np.sqrt(((E ** 2) @ Av) * R2)
            r = np.divide(num, den, out=np.zeros_like(num), where=den > 0)
            return r * np.sqrt(np.maximum(n - 2, 1))
        Eb = (v[None, :] >= cuts[:, None]).astype(float); S0 = score(res(Eb))
        best = (-np.inf, None, None, None)
        for c in range(len(cuts)):
            sp, ip = B.win_obs(S0[c], pos); sn, inn = B.win_obs(-S0[c], pos)
            for st_, w_, sg in ((sp, ip, 1), (sn, inn, -1)):
                if w_ is not None and st_ > best[0]: best = (st_, w_, sg, c)
        if best[1] is None:
            rows.append(dict(base, status="no_window", n_persons=len(idx))); continue
        stat, (i0, i1), sign, c0 = best
        groups = [np.where(a_i == u)[0] for u in ua if (a_i == u).sum() > 1]
        exceed = 0; nperm = 0
        while nperm < MAXPERM and exceed < RSTOP:
            Bn = min(BATCH, MAXPERM - nperm); V = np.tile(v, (Bn, 1))
            for g in groups: V[:, g] = v[g][np.argsort(rng.random((Bn, len(g))), axis=1)]
            E = (V[:, None, :] >= cuts[None, :, None]).astype(float).reshape(Bn * len(cuts), -1)
            S = score(res(E)); sm = np.maximum(B.win_stat_batch(S, pos), B.win_stat_batch(-S, pos)).reshape(Bn, len(cuts)).max(1)
            ex = np.cumsum(sm >= stat - 1e-12)
            if exceed + ex[-1] >= RSTOP:
                j = int(np.argmax(exceed + ex >= RSTOP)); nperm += j + 1; exceed += int(ex[j]); break
            nperm += Bn; exceed += int(ex[-1])
        e = res(Eb[c0][None, :])[0]
        wm = np.nanmean(Mk[:, i0:i1 + 1], axis=1); okw = np.isfinite(wm)
        wr = B.resid(np.where(okw, wm, np.nanmean(wm))[:, None], Zi)[:, 0]
        eta2 = float(np.corrcoef(e[okw], wr[okw])[0, 1] ** 2) if okw.sum() > 10 else np.nan
        rows.append(dict(base, status="ok", n_persons=len(idx), stat=stat * sign, sign=sign, cutoff=float(cuts[c0]), n_cuts=len(cuts), n_carriers=int((v >= cuts[c0]).sum()),
                         w_start=int(pos[i0]), w_end=int(pos[i1]), w_ncpg=i1 - i0 + 1, exceed=exceed, nperm=nperm, p=(exceed + 1) / (nperm + 1), eta2=eta2, n_win_persons=int(okw.sum())))
    pd.DataFrame(rows).to_csv(SD + sname + "_" + chrom + ".csv", index=False)
    return sname + "_" + chrom, len(rows), round(time.time() - t0, 1)
if __name__ == "__main__":
    only = os.environ.get("F23_ONLY"); jobs = [(s, "chr%d" % c) for s in ["old", "new1", "new2"] for c in range(1, 23)]
    if only: jobs = [j for j in jobs if (j[0] + "_" + j[1]) in only.split(",")]
    jobs = [j for j in jobs if not os.path.exists(SD + j[0] + "_" + j[1] + ".csv")]
    jobs = [j for j in jobs if os.path.exists(OUT + "meth/" + j[0] + "_" + j[1] + ".npz")]
    with Pool(int(os.environ.get("F23_WORKERS", 8))) as P:
        for r in P.imap_unordered(job, jobs): print(r, flush=True)
    print("SCAN DONE", flush=True)
