#!/usr/bin/env python3
"""Fig 3 stage 31: allele table = per person x locus x haplotype (HP 1/2): read count, median spanning-read tract length (bp, from stage 30) and flank methylation (nmod, cov) from the packed pb-CpG-tools haplotype beds, flank = repeat +-1 kb excluding the 30 bp anchors on each side (same as stage 30).
Env: F3_TRGT (1 = match haplotypes to TRGT alleles), F3_LENCOL (tract_bp | tract_bp_w), F3_WIN (csv bed_idx,w_start,w_end: one window per locus from the shared window rule, stage 12b long scan; cov/nmod are over that window, cov_flank/nmod_flank over the whole flank), F3_OUT, F3_MAP (stage-10 locus_packed_map.csv), F3_PERS, F3_N, F3_WORKERS, F3_PACK_OLD, F3_PACK_NEW1, F3_PACK_NEW2. Out: F3_OUT/alleles/<person>.tsv.gz (internal). Resumable."""
import os, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
E = os.environ; OUT = E["F3_OUT"]; FL = 1000; ANCH = 30
os.makedirs(OUT + "/alleles", exist_ok=True)
mp = pd.read_csv(E["F3_MAP"]); mp = mp[mp.outlier].reset_index(drop=True)
WIN = pd.read_csv(E["F3_WIN"]); mp = mp.merge(WIN, on="bed_idx", how="inner")
PK = {"old": E["F3_PACK_OLD"], "new1": E["F3_PACK_NEW1"], "new2": E["F3_PACK_NEW2"]}
TRGT = E.get("F3_TRGT") == "1"  # 2026-12-21: assign each haplotype to its nearest TRGT allele (len_bp = TRGT allele length when matched)
if TRGT:
    _UA1 = np.load(E["F3_UNIV"] + "/a1.npy", mmap_mode="r"); _UA2 = np.load(E["F3_UNIV"] + "/a2.npy", mmap_mode="r")
    _pp = pd.read_csv(E["F3_PERS"]); _PC = dict(zip(_pp.person.astype(int), _pp.col.astype(int)))
def _tol(x): return max(0.3 * x, 30.0)
def trgt_match(out, p):
    """adds len_read (read median), trgt_len (assigned TRGT allele), match (0 none, 1 haplotype reads match the allele, 2 by exclusion: the other haplotype matched the other allele), match_err; len_bp = trgt_len where match > 0"""
    col = _PC[int(p)]; out["len_read"] = out["len_bp"]; out["trgt_len"] = np.nan; out["match"] = 0; out["match_err"] = np.nan
    cv = out[out.n_reads >= 2]
    for b, g in cv.groupby("bed_idx"):
        a = [float(_UA1[int(b), col]), float(_UA2[int(b), col])]
        if min(a) <= 0: continue
        ix = {int(h): i for h, i in zip(g.hp, g.index)}; m = {int(h): float(v) for h, v in zip(g.hp, g.len_read)}
        allidx = out.index[out.bed_idx == b]; oth = {int(h): i for h, i in zip(out.loc[allidx, "hp"], allidx)}
        if len(m) == 2:
            c0 = abs(m[1] - a[0]) + abs(m[2] - a[1]); c1 = abs(m[1] - a[1]) + abs(m[2] - a[0]); asg = {1: a[0], 2: a[1]} if c0 <= c1 else {1: a[1], 2: a[0]}
            for h in (1, 2):
                e = abs(m[h] - asg[h]); out.loc[ix[h], "match_err"] = e
                if e <= _tol(asg[h]): out.loc[ix[h], ["trgt_len", "match"]] = [asg[h], 1]
        else:
            h = list(m)[0]; i = int(np.argmin([abs(m[h] - a[0]), abs(m[h] - a[1])])); e = abs(m[h] - a[i]); out.loc[ix[h], "match_err"] = e
            if e <= _tol(a[i]):
                out.loc[ix[h], ["trgt_len", "match"]] = [a[i], 1]
                o = 2 if h == 1 else 1
                if o in oth and abs(a[1 - i] - a[i]) > _tol(a[i]): out.loc[oth[o], ["trgt_len", "match"]] = [a[1 - i], 2]
    k = out.match > 0; out.loc[k, "len_bp"] = out.loc[k, "trgt_len"]
    return out
def one(p):
    outf = OUT + "/alleles/%s.tsv.gz" % p
    if os.path.exists(outf): return p, -1
    rf = OUT + "/reads/%s.tsv.gz" % p
    if not os.path.exists(rf): return p, -2
    R = pd.read_csv(rf, sep="\t"); R = R[R.hp.isin([1, 2])]
    _lc = E.get("F3_LENCOL", "tract_bp"); R = R.dropna(subset=[_lc])  # tract_bp_w = wide-window length (stage 30 F3_LENWIN)
    g = R.groupby(["bed_idx", "hp"])[_lc].agg(n_reads="size", len_bp="median").reset_index()
    rows = []
    for st, d in PK.items():
        f = os.path.join(d, "%s.npy" % p)
        if not os.path.exists(f): continue
        a = np.load(f); o = np.load(os.path.join(d, "%s.off.npy" % p))
        for ch, L in mp[mp.packed_set == st].groupby("chrom"):
            ci = int(ch[3:]); blk = a[o[ci - 1]:o[ci]]
            for h in (1, 2):
                b = blk[blk["hap"] == h]
                if len(b) == 0: continue
                b = b[np.argsort(b["pos"], kind="stable")]; pos = b["pos"]
                cc = np.r_[0, np.cumsum(b["cov"].astype(np.int64))]; cm = np.r_[0, np.cumsum(b["nmod"].astype(np.int64))]
                S = L.start.values; Ee = L.end.values
                l0 = np.searchsorted(pos, S - FL); l1 = np.searchsorted(pos, S - ANCH)
                r0 = np.searchsorted(pos, Ee + ANCH + 1); r1 = np.searchsorted(pos, Ee + FL, side="right")
                cov_f = cc[l1] - cc[l0] + cc[r1] - cc[r0]; nm_f = cm[l1] - cm[l0] + cm[r1] - cm[r0]
                w0 = np.searchsorted(pos, L.w_start.values); w1 = np.searchsorted(pos, L.w_end.values, side="right")
                rows.append(pd.DataFrame({"bed_idx": L.bed_idx.values, "hp": h, "cov": cc[w1] - cc[w0], "nmod": cm[w1] - cm[w0], "cov_flank": cov_f, "nmod_flank": nm_f}))
    if not rows: return p, 0
    M = pd.concat(rows); out = g.merge(M, on=["bed_idx", "hp"], how="outer"); out.insert(0, "person", p)
    if TRGT: out = trgt_match(out.reset_index(drop=True), p)
    out.to_csv(outf, sep="\t", index=False); return p, len(out)
if __name__ == "__main__":
    pers = pd.read_csv(E["F3_PERS"]).person.astype(str).tolist(); n = int(E.get("F3_N", 0))
    if n: pers = pers[:n]
    with ProcessPoolExecutor(int(E.get("F3_WORKERS", 4))) as ex:
        for k, res in enumerate(ex.map(one, pers)):
            if k % 200 == 0 or res[1] == -2: pass
    print("STAGE31 DONE", flush=True)
