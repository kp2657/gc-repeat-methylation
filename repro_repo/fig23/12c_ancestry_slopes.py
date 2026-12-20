#!/usr/bin/env python3
"""Stage 12c: per-ancestry slopes of the detected window's mean methylation on the exposure (within-ancestry OLS, covariates
intercept+age+sex+16 PCs). Input: 12b scan table (window per locus). Output F23_OUT/scan_EXPO_anc/SET_CHROM.csv with beta_k, se_k, n_k per ancestry.
A locus-ancestry is TESTABLE (decided later in 12d) when n_k >= NMIN persons with a window mean and se finite > 0 (thresholds from band344: NMIN 6, PMIN 4).
Env: F23_OUT, F23_EXPO, F23_WORKERS, F23_ONLY."""
import os, numpy as np, pandas as pd, time
from multiprocessing import Pool
OUT = os.environ["F23_OUT"]; EXPO = os.environ.get("F23_EXPO", "sum"); SHIFT = int(os.environ.get("F23_SHIFT", "0"))
TAG = EXPO + ("_shift%d" % SHIFT if SHIFT else "")
SD = OUT + "scan_" + TAG + "_anc/"; os.makedirs(SD, exist_ok=True)
def job(args):
    sname, chrom = args; t0 = time.time()
    scan = pd.read_csv(OUT + "scan_" + TAG + "/" + sname + "_" + chrom + ".csv"); scan = scan[scan.status == "ok"].set_index("bed_idx")
    z = np.load(OUT + "meth/" + sname + "_" + chrom + ".npz"); bed = z["bed_idx"]; POS = z["pos"]; INT = z["intract"]; M = z["M"]
    mp = pd.read_csv(OUT + "locus_packed_map.csv"); row = {int(b): i for i, b in enumerate(mp["bed_idx"])}
    L = np.load(OUT + "len_" + EXPO + ".npy", mmap_mode="r")
    pers = pd.read_csv(OUT + "persons_analysis.csv"); pcs = np.load(OUT + "pcs.npy")
    anc = pers["anc"].values; ua = sorted(set(anc))
    cov = np.column_stack([np.ones(len(pers)), pers["age"].values, pers["male"].values, pcs]).astype(float); okc = np.isfinite(cov).all(1)
    rows = []
    for li in range(len(bed)):
        b = int(bed[li])
        if b not in scan.index: continue
        w = scan.loc[b]; e0 = np.asarray(L[(row[b] + SHIFT) % L.shape[0]], dtype=float)
        k = (POS[li] >= 0) & (~INT[li]); pos = POS[li][k].astype(np.int64); o = np.argsort(pos); pos = pos[o]
        j = np.where((pos >= w.w_start) & (pos <= w.w_end))[0]
        Mk = M[li][k][o][j].astype(float)  # window CpGs x persons
        with np.errstate(all="ignore"): wm = np.nanmean(Mk, axis=0)
        d = dict(bed_idx=b)
        for u in ua:
            s = np.where((anc == u) & okc & np.isfinite(e0) & np.isfinite(wm))[0]
            d["n_" + u] = len(s); d["beta_" + u] = np.nan; d["se_" + u] = np.nan
            if len(s) >= 8:
                X = np.column_stack([e0[s], cov[s][:, :3], cov[s][:, 3:]]); 
                if np.linalg.matrix_rank(X) < X.shape[1]: X = np.column_stack([e0[s], cov[s][:, :3]])
                if np.linalg.matrix_rank(X) < X.shape[1] or len(s) <= X.shape[1] + 1: continue
                y = wm[s]; bh, *_ = np.linalg.lstsq(X, y, rcond=None); res = y - X @ bh
                s2 = (res @ res) / (len(s) - X.shape[1]); XtXi = np.linalg.inv(X.T @ X)
                d["beta_" + u] = float(bh[0]); d["se_" + u] = float(np.sqrt(s2 * XtXi[0, 0]))
        rows.append(d)
    pd.DataFrame(rows).to_csv(SD + sname + "_" + chrom + ".csv", index=False)
    return sname + "_" + chrom, len(rows), round(time.time() - t0, 1)
if __name__ == "__main__":
    only = os.environ.get("F23_ONLY"); jobs = [(s, "chr%d" % c) for s in ["old", "new1", "new2"] for c in range(1, 23)]
    if only: jobs = [j for j in jobs if (j[0] + "_" + j[1]) in only.split(",")]
    jobs = [j for j in jobs if os.path.exists(OUT + "scan_" + TAG + "/" + j[0] + "_" + j[1] + ".csv") and not os.path.exists(SD + j[0] + "_" + j[1] + ".csv")]
    with Pool(int(os.environ.get("F23_WORKERS", "8"))) as P:
        for r in P.imap_unordered(job, jobs): print(r, flush=True)
    print("ANC DONE", flush=True)
