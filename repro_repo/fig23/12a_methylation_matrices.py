#!/usr/bin/env python3
"""Fig 2/3 stage 12a: per-locus person x CpG methylation matrices (haplotypes pooled: sum nmod / sum cov per person per CpG; NaN where no coverage; NO coverage floor).
One job per (packed set, chromosome); locus CpG set = union of CpG positions seen in a fixed random sample of persons (seed 1, F23_NSAMP persons, default 400) inside repeat +-1 kb.
Inputs (env): F23_MAP (stage 10 locus_packed_map.csv), F23_PERS (stage 11 persons_analysis.csv), F23_PACK_OLD/NEW1/NEW2, F23_OUT, F23_WORKERS.
Out: F23_OUT/meth/<set>_<chrom>.npz with arrays bed_idx[L], pos[L,K] (int32, -1 pad), intract[L,K], M[L,K,P] float16 (NaN = missing), persons[P]."""
import os, sys, numpy as np, pandas as pd, concurrent.futures as cf
E = os.environ; OUT = os.path.join(E["F23_OUT"], "meth"); os.makedirs(OUT, exist_ok=True); W = 1000
mp = pd.read_csv(E["F23_MAP"]); pt = pd.read_csv(E["F23_PERS"]); persons = pt.person.values
PK = {"old": E["F23_PACK_OLD"], "new1": E["F23_PACK_NEW1"], "new2": E["F23_PACK_NEW2"]}
CODE = {"chr%d" % i: i for i in range(1, 23)}
def job(args):
    sset, chrom = args
    fn = os.path.join(OUT, "%s_%s.npz" % (sset, chrom))
    if os.path.exists(fn): return sset, chrom, -1
    d = mp[(mp.packed_set == sset) & (mp.chrom == chrom)].sort_values("start")
    if len(d) == 0: return sset, chrom, 0
    c = CODE[chrom]; lo = d.start.values - W; hi = d["end"].values + W
    def seg(p):
        a = np.load(os.path.join(PK[sset], "%d.npy" % p), mmap_mode="r"); off = np.load(os.path.join(PK[sset], "%d.off.npy" % p))
        return a[off[c - 1]:off[c]]
    rng = np.random.default_rng(1); samp = rng.choice(persons, min(int(E.get("F23_NSAMP", 400)), len(persons)), replace=False)
    sets = [set() for _ in range(len(d))]
    for p in samp:
        s = seg(p); pos = np.asarray(s["pos"])
        for r in range(len(d)):
            a = np.searchsorted(pos, lo[r]); b = np.searchsorted(pos, hi[r])
            if b > a: sets[r].update(np.unique(pos[a:b]).tolist())
    LP = [np.array(sorted(x), dtype=np.int32) for x in sets]; K = max(1, max(len(x) for x in LP))
    posm = np.full((len(d), K), -1, np.int32)
    for r, x in enumerate(LP): posm[r, :len(x)] = x
    M = np.full((len(d), K, len(persons)), np.nan, np.float16)
    for pi, p in enumerate(persons):
        s = seg(p); pos = np.asarray(s["pos"]); nm = np.asarray(s["nmod"], dtype=np.float32); cv = np.asarray(s["cov"], dtype=np.float32)
        for r in range(len(d)):
            x = LP[r]
            if len(x) == 0: continue
            a = np.searchsorted(pos, lo[r]); b = np.searchsorted(pos, hi[r])
            if b <= a: continue
            k = np.searchsorted(x, pos[a:b]); k[k >= len(x)] = len(x) - 1; ok = x[k] == pos[a:b]
            num = np.zeros(len(x), np.float32); den = np.zeros(len(x), np.float32)
            np.add.at(num, k[ok], nm[a:b][ok]); np.add.at(den, k[ok], cv[a:b][ok])
            g = den > 0; row = np.full(len(x), np.nan, np.float32); row[g] = num[g] / den[g]; M[r, :len(x), pi] = row
    intract = (posm >= d.start.values[:, None]) & (posm < d["end"].values[:, None])
    np.savez(fn + ".tmp.npz", bed_idx=d.bed_idx.values, pos=posm, intract=intract, M=M, persons=persons); os.rename(fn + ".tmp.npz", fn)
    return sset, chrom, len(d)
if __name__ == "__main__":
    jobs = [(s, "chr%d" % i) for s in ("old", "new1", "new2") for i in range(1, 23)]
    only = E.get("F23_ONLY")
    if only: jobs = [j for j in jobs if "%s_%s" % j in only.split(",")]
    with cf.ProcessPoolExecutor(int(E.get("F23_WORKERS", 8))) as ex:
        for s, c, n in ex.map(job, jobs): print(s, c, n, flush=True)
