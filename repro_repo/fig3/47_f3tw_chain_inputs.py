"""Fig 3 stage 47: rebuild the composer inputs that depend on the per-locus cutoff and window (windows_f3tw.csv, f3tw_all_delta.csv, f3tw_final_effects.csv).
delta = mean window methylation of exposed (person max length >= cutoff) minus unexposed persons, from the frozen f3tw arm. The effects table column diff is this delta and n_hi the exposed count (the earlier paired-heterozygote difference is not recomputed here).
Env: F3_OUT (chain dir), F23_OUT."""
import os, glob, numpy as np, pandas as pd
O = os.environ["F3_OUT"]; F = os.environ["F23_OUT"]
S = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(F + "scan_f3tw/*.csv")) if os.path.getsize(f) > 2], ignore_index=True)
S = S[S.status == "ok"]
S[["bed_idx", "w_start", "w_end", "w_ncpg"]].astype({"bed_idx": int}).to_csv(O + "/windows_f3tw.csv", index=False)
mp = pd.read_csv(F + "locus_packed_map.csv"); row = {int(b): i for i, b in enumerate(mp["bed_idx"])}
L = np.load(F + "len_f3tw.npy", mmap_mode="r")
W = S.set_index("bed_idx"); out = {}
for sname in ["old", "new1", "new2"]:
    for c in range(1, 23):
        p = F + "meth/%s_chr%d.npz" % (sname, c)
        if not os.path.exists(p): continue
        z = np.load(p); bed = z["bed_idx"]; POS = z["pos"]; INT = z["intract"]; M = z["M"]
        for li in range(len(bed)):
            b = int(bed[li])
            if b not in W.index or b not in row: continue
            w = W.loc[b]; k = (POS[li] > 0) & (~INT[li].astype(bool)); pos = POS[li][k].astype(np.int64); o = np.argsort(pos); pos = pos[o]
            j = np.where((pos >= w.w_start) & (pos <= w.w_end))[0]
            if len(j) == 0: continue
            Mk = M[li][k][o][j].astype(float)
            with np.errstate(all="ignore"): wm = np.nanmean(Mk, axis=0)
            e = np.asarray(L[row[b]], float); a = np.isfinite(wm) & (e == 1); u = np.isfinite(wm) & (e == 0)
            if a.sum() and u.sum(): out[b] = (float(wm[a].mean() - wm[u].mean()), int(a.sum()))
D = pd.DataFrame([(b, v[0]) for b, v in out.items()], columns=["bed_idx", "delta"]); D.to_csv(O + "/f3tw_all_delta.csv", index=False)
fin = pd.read_csv(F + "finemap_f3tw_final_both095.csv")
fin["diff"] = fin.bed_idx.map(lambda b: out.get(int(b), (np.nan, 0))[0]); fin["n_hi"] = fin.bed_idx.map(lambda b: out.get(int(b), (np.nan, 0))[1])
fin.to_csv(O + "/f3tw_final_effects.csv", index=False)
print("windows", len(S), "delta", len(D), "effects", len(fin), "delta_ok", int(fin["diff"].notna().sum()))
