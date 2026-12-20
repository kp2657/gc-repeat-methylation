#!/usr/bin/env python3
"""Fig 3 stage 31: allele table = per person x locus x haplotype (HP 1/2): read count, median spanning-read tract length (bp, from stage 30) and flank methylation (nmod, cov) from the packed pb-CpG-tools haplotype beds, flank = repeat +-1 kb excluding the 30 bp anchors on each side (same as stage 30).
Env: F3_WIN (csv bed_idx,w_start,w_end: one window per locus from the shared window rule, stage 12b long scan; cov/nmod are over that window, cov_flank/nmod_flank over the whole flank), F3_OUT, F3_MAP (stage-10 locus_packed_map.csv), F3_PERS, F3_N, F3_WORKERS, F3_PACK_OLD, F3_PACK_NEW1, F3_PACK_NEW2. Out: F3_OUT/alleles/<person>.tsv.gz (internal). Resumable."""
import os, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
E = os.environ; OUT = E["F3_OUT"]; FL = 1000; ANCH = 30
os.makedirs(OUT + "/alleles", exist_ok=True)
mp = pd.read_csv(E["F3_MAP"]); mp = mp[mp.outlier].reset_index(drop=True)
WIN = pd.read_csv(E["F3_WIN"]); mp = mp.merge(WIN, on="bed_idx", how="inner")
PK = {"old": E["F3_PACK_OLD"], "new1": E["F3_PACK_NEW1"], "new2": E["F3_PACK_NEW2"]}
def one(p):
    outf = OUT + "/alleles/%s.tsv.gz" % p
    if os.path.exists(outf): return p, -1
    rf = OUT + "/reads/%s.tsv.gz" % p
    if not os.path.exists(rf): return p, -2
    R = pd.read_csv(rf, sep="\t"); R = R[R.hp.isin([1, 2])]
    g = R.groupby(["bed_idx", "hp"]).tract_bp.agg(n_reads="size", len_bp="median").reset_index()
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
    out.to_csv(outf, sep="\t", index=False); return p, len(out)
if __name__ == "__main__":
    pers = pd.read_csv(E["F3_PERS"]).person.astype(str).tolist(); n = int(E.get("F3_N", 0))
    if n: pers = pers[:n]
    with ProcessPoolExecutor(int(E.get("F3_WORKERS", 4))) as ex:
        for k, res in enumerate(ex.map(one, pers)):
            if k % 200 == 0 or res[1] == -2: pass
    print("STAGE31 DONE", flush=True)
