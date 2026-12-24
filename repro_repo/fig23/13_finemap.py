#!/usr/bin/env python3
"""Stage 13: fine-mapping funnel for candidate loci (Fig 2: exposure sum; Fig 3: exposure long). Per locus: plink2 export of +-250 kb SNPs (MAF>=1%, biallelic)
from the AoU ACAF pgen for the analysis persons; outcome = window mean methylation (12b window, flank CpGs), exposure + SNPs residualised on intercept+age+sex+16 PCs+ancestry;
candidate set = repeat length + up to MAXVAR (2000) SNPs with the strongest marginal |z| (same set for both methods); SuSiE (susieR, L=5) and FINEMAP (sss, 5 causal) PIPs. FINEMAP sss is stochastic (no seed flag): repeat PIPs vary by about 1e-3 between reruns, tiers did not change; the secs column is timing.
Detected = SuSiE repeat PIP>0.95; Confirmed = Detected and FINEMAP repeat PIP>0.5. Env: F23_OUT, F23_EXPO, F23_ETA (min eta2; Fig 2 uses 0.05, Fig 3 uses 0), F23_GAIN_ONLY, F23_WORKERS, F23_LIMIT, F23_TMP."""
import os, sys, subprocess, shutil, numpy as np, pandas as pd, time
from multiprocessing import Pool
OUT = os.environ["F23_OUT"]; EXPO = os.environ.get("F23_EXPO", "sum"); ETA = float(os.environ.get("F23_ETA", "0.05")); GAIN = os.environ.get("F23_GAIN_ONLY", "0") == "1"
MAXVAR = int(os.environ.get("F23_MAXVAR", "2000")); H = os.path.expanduser("~/"); TMP = os.environ.get("F23_TMP", H + "fig23_run/fm_tmp/")
PGEN = H + "workspace/vwb-aou-datasets-controlled-v9/v9/wgs/short_read/snpindel/acaf_threshold/pgen/acaf_threshold."
PLINK = "/opt/workbench-tools/binaries/bin/plink2"; FINEMAP = H + "envs/finemap/bin/finemap"; HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
OD = OUT + "finemap_" + EXPO + "/"; os.makedirs(OD, exist_ok=True); os.makedirs(TMP, exist_ok=True)
def resid(Y, Z): return Y - Z @ np.linalg.lstsq(Z, Y, rcond=None)[0]

def cond_stats(y, rep, Xr, zs):
    """Repeat effect given the lead SNP (max marginal |z|, +/-250kb) and given the top 3 forward-selected SNPs. y, rep, Xr: residualised on covariates, standardised."""
    from scipy import stats as _st
    n_ = len(y)
    def fit(S):
        A = np.column_stack([rep, S]) if S.shape[1] else rep[:, None]
        G = np.linalg.pinv(A.T @ A); bb = G @ (A.T @ y); r = y - A @ bb
        k_ = A.shape[1]; s2 = (r @ r) / (n_ - k_ - 1); se_ = np.sqrt(s2 * G[0, 0])
        t_ = bb[0] / se_; return float(bb[0]), float(t_), float(2 * _st.t.sf(abs(t_), n_ - k_ - 1))
    out = {}
    out["marg_beta"], out["marg_t"], out["marg_p"] = fit(np.empty((n_, 0)))
    lead = int(np.argmax(zs)); S1 = Xr[:, [lead]]
    out["cond1_beta"], out["cond1_t"], out["cond1_p"] = fit(S1)
    out["cond1_ratio"] = out["cond1_beta"] / out["marg_beta"] if out["marg_beta"] != 0 else np.nan
    out["cond1_sign_ok"] = bool(np.sign(out["cond1_beta"]) == np.sign(out["marg_beta"]))
    out["r_rep_lead"] = float(np.corrcoef(rep, Xr[:, lead])[0, 1])
    sel = []; r = y.copy()
    for _ in range(3):
        zz = np.abs(Xr.T @ r); zz[sel] = 0; sel.append(int(np.argmax(zz)))
        Sx = Xr[:, sel]; r = y - Sx @ np.linalg.lstsq(Sx, y, rcond=None)[0]
    out["cond3_beta"], out["cond3_t"], out["cond3_p"] = fit(Xr[:, sel])
    out["cond3_sign_ok"] = bool(np.sign(out["cond3_beta"]) == np.sign(out["marg_beta"]))
    return out, lead

def one(li, sname, chrom, bed, locus, w, ctx):
    pers, cov, e0, M, POS, INT = ctx; t0 = time.time(); d = TMP + "%s_%d/" % (EXPO, bed); os.makedirs(d, exist_ok=True)
    k = (POS[li] >= 0) & (~INT[li]); pos = POS[li][k].astype(np.int64); o = np.argsort(pos); pos = pos[o]
    j = np.where((pos >= w.w_start) & (pos <= w.w_end))[0]; Mk = M[li][k][o][j].astype(float)
    with np.errstate(all="ignore"): wm = np.nanmean(Mk, axis=0)
    use = np.isfinite(wm) & np.isfinite(e0) & np.isfinite(cov).all(1); idx = np.where(use)[0]
    c = int(str(locus.chrom).replace("chr", "")); lo = max(int(locus.start) - 250000, 1); hi = int(locus.end) + 250000
    pd.DataFrame({"#IID": pers["person"].values[idx].astype(int)}).to_csv(d + "keep.txt", index=False)
    r = subprocess.run([PLINK, "--pfile", PGEN + "chr%d" % c, "--chr", str(c), "--from-bp", str(lo), "--to-bp", str(hi), "--keep", d + "keep.txt", "--max-alleles", "2", "--maf", "0.01",
                        "--export", "A", "--memory", "5000", "--threads", "1", "--out", d + "g"], capture_output=True, text=True)
    if not os.path.exists(d + "g.raw"): return dict(bed_idx=bed, status="plink_fail")
    G = pd.read_csv(d + "g.raw", sep="\t"); ids = G["IID"].values; Gm = G.iloc[:, 6:]; snps = list(Gm.columns); Gm = Gm.values.astype(float)
    pos_i = {int(p): i for i, p in enumerate(pers["person"].values[idx].astype(int))}; ordr = np.array([pos_i[int(i)] for i in ids])
    X = np.full_like(Gm, np.nan); X[ordr] = Gm; n = len(idx)
    cm = np.nanmean(X, axis=0); X = np.where(np.isfinite(X), X, cm); keep = X.std(0) > 0; X = X[:, keep]; snps = [s for s, kk in zip(snps, keep) if kk]
    Z = cov[idx]; y = resid(wm[idx][:, None], Z)[:, 0]; rep = resid(e0[idx][:, None], Z)[:, 0]; Xr = resid(X, Z)
    sd = Xr.std(0); Xr = Xr / np.where(sd > 0, sd, 1); rep = rep / rep.std(); y = y / y.std()
    zs = np.abs(Xr.T @ y) / np.sqrt(n)
    condx, lead_i = cond_stats(y, rep, Xr, zs); condx["cond_lead_snp"] = snps[lead_i]
    top = np.argsort(-zs)[:MAXVAR]; top.sort(); Xs = np.column_stack([rep, Xr[:, top]]); names = ["REPEAT"] + [snps[i] for i in top]; p = Xs.shape[1]
    Xs.astype("float64").flatten(order="F").tofile(d + "X.bin"); y.astype("float64").tofile(d + "y.bin")
    subprocess.run(["Rscript", HERE + "13_susie.R", str(n), str(p), d], capture_output=True, text=True)
    if not os.path.exists(d + "susie_pip.tsv"): return dict(bed_idx=bed, status="susie_fail", n=n, p=p)
    sp = pd.read_csv(d + "susie_pip.tsv", sep="\t")["pip"].values; meta = open(d + "susie_meta.txt").read().split()
    b = (Xs.T @ y) / n; res2 = ((y[:, None] - Xs * b) ** 2).sum(0) / (n - 2); se = np.sqrt(res2 / n); maf = np.r_[0.5, np.minimum(X[:, top].mean(0) / 2, 1 - X[:, top].mean(0) / 2)]
    pd.DataFrame({"rsid": names, "chromosome": c, "position": np.arange(1, p + 1), "allele1": "A", "allele2": "C", "maf": maf, "beta": b, "se": se}).to_csv(d + "f.z", sep=" ", index=False)
    np.savetxt(d + "f.ld", np.corrcoef(Xs.T), fmt="%.5f")
    open(d + "f.master", "w").write("z;ld;snp;config;cred;log;n_samples\nf.z;f.ld;f.snp;f.config;f.cred;f.log;%d\n" % n)
    if os.environ.get("F23_FINEMAP", "0") == "1": subprocess.run([FINEMAP, "--sss", "--in-files", d + "f.master", "--n-causal-snps", "5"], capture_output=True, text=True, cwd=d)
    fp = np.nan; fl = None
    if os.path.exists(d + "f.snp"):
        fs = pd.read_csv(d + "f.snp", sep=" "); fp = float(fs.loc[fs.rsid == "REPEAT", "prob"].iloc[0]); fs2 = fs[fs.rsid != "REPEAT"].sort_values("prob", ascending=False); fl = fs2.rsid.iloc[0]
    lead = int(np.argmax(sp[1:])) + 1; lr = float(np.corrcoef(Xs[:, 0], Xs[:, lead])[0, 1])
    out = dict(bed_idx=bed, status="ok", n=n, nvar=p, susie_pip_repeat=float(sp[0]), finemap_pip_repeat=fp, susie_cs=int(meta[0]), susie_conv=int(meta[1]),
               lead_snp=names[lead], lead_snp_pip=float(sp[lead]), lead_snp_r_repeat=lr, secs=round(time.time() - t0, 1))
    out.update(condx)
    shutil.rmtree(d, ignore_errors=True); return out
def job(args):
    sname, chrom, cand = args
    scan = pd.read_csv(OUT + "scan_" + EXPO + "/" + sname + "_" + chrom + ".csv").set_index("bed_idx")
    z = np.load(OUT + "meth/" + sname + "_" + chrom + ".npz"); bed = z["bed_idx"]; POS = z["pos"]; INT = z["intract"]; M = z["M"]
    mp = pd.read_csv(OUT + "locus_packed_map.csv"); row = {int(b): i for i, b in enumerate(mp["bed_idx"])}; mp = mp.set_index("bed_idx")
    L = np.load(OUT + "len_" + EXPO + ".npy", mmap_mode="r"); pers = pd.read_csv(OUT + "persons_analysis.csv"); pcs = np.load(OUT + "pcs.npy")
    anc = pers["anc"].values; ua = sorted(set(anc)); A = np.stack([(anc == u).astype(float) for u in ua[1:]], 1)
    cov = np.column_stack([np.ones(len(pers)), pers["age"].values, pers["male"].values, pcs, A]).astype(float)
    rows = []
    for li in range(len(bed)):
        b = int(bed[li])
        if b not in cand: continue
        e0 = np.asarray(L[row[b]], dtype=float)
        try: rows.append(one(li, sname, chrom, b, mp.loc[b], scan.loc[b], (pers, cov, e0, M, POS, INT)))
        except Exception as ex: rows.append(dict(bed_idx=b, status="error:" + str(ex)[:80]))
        pd.DataFrame(rows).to_csv(OD + sname + "_" + chrom + ".csv", index=False)
    return sname + "_" + chrom, len(rows)
if __name__ == "__main__":
    T = pd.read_csv(OUT + "fig2_" + EXPO + "/locus_table.csv"); m = T.replicated & (T.eta2 >= ETA)
    if GAIN: m &= T.sign == 1
    C = T[m]; lim = int(os.environ.get("F23_LIMIT", "0"))
    if lim: C = C.head(lim)
    print("candidates", len(C), flush=True)
    jobs = [(s, ch, set(g.bed_idx.astype(int))) for (s, ch), g in C.groupby(["packed_set", "chrom"])]
    jobs = [j for j in jobs if not os.path.exists(OD + j[0] + "_" + j[1] + ".csv")]
    with Pool(int(os.environ.get("F23_WORKERS", "8"))) as P:
        for r in P.imap_unordered(job, jobs): print(r, flush=True)
    print("FINEMAP DONE", flush=True)
