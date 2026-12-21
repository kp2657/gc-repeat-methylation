"""40_example_tracks.py: per-CpG per-haplotype methylation for the Fig 3 example loci (INTERNAL, person-level). Same packed pb-CpG-tools haplotype beds as stage 31.
Env: F3_OUT, F23_OUT (locus_packed_map.csv), F3_WIN (windows csv), F3_BEDS (comma list of bed_idx:direction), F3_PACK_OLD/NEW1/NEW2, F3_NCOM (common persons per locus, default 60), F3_NCALL (called alleles per locus, default 60).
Out: F3_OUT/tracks_INTERNAL.csv with bed_idx, person, hp, group (called/common), pos, cov, nmod, in_win, plus tracks_loci.csv (bed_idx, start, end, w_start, w_end)."""
import os, numpy as np, pandas as pd
E = os.environ; O = E["F3_OUT"]; FL = 1000
mp = pd.read_csv(E["F23_OUT"] + "locus_packed_map.csv").merge(pd.read_csv(E["F3_WIN"])[["bed_idx", "w_start", "w_end"]], on="bed_idx")
PK = {"old": E["F3_PACK_OLD"], "new1": E["F3_PACK_NEW1"], "new2": E["F3_PACK_NEW2"]}
cand = pd.read_csv(O + "/cand_alleles_INTERNAL.csv"); cloud = pd.read_csv(O + "/common_cloud_INTERNAL.csv"); rng = np.random.RandomState(1)
out = []; meta = []
for tok in E["F3_BEDS"].split(","):
    bi, d = tok.split(":"); bi = int(bi); L = mp[mp.bed_idx == bi].iloc[0]; meta.append(dict(bed_idx=bi, start=L.start, end=L.end, w_start=L.w_start, w_end=L.w_end, chrom=L.chrom))
    cc = cand[(cand.bed_idx == bi) & (cand[d] == 1)]; cc = cc.sample(min(len(cc), int(E.get("F3_NCALL", 60))), random_state=1)
    cm = cloud[cloud.bed_idx == bi]; cm = cm.sample(min(len(cm), int(E.get("F3_NCOM", 60))), random_state=1)
    sel = [(r.person, r.hp, "called") for r in cc.itertuples()] + [(r.person, r.hp, "common") for r in cm.itertuples()]
    ci = int(str(L.chrom)[3:]); d_ = PK[L.packed_set]
    for p, hp, grp in sel:
        f = os.path.join(d_, "%s.npy" % p)
        if not os.path.exists(f): continue
        a = np.load(f, mmap_mode="r"); o = np.load(os.path.join(d_, "%s.off.npy" % p)); blk = a[o[ci - 1]:o[ci]]
        b = blk[(blk["hap"] == hp) & (blk["pos"] >= L.start - FL) & (blk["pos"] <= L.end + FL)]
        if len(b) == 0: continue
        out.append(pd.DataFrame({"bed_idx": bi, "person": p, "hp": hp, "group": grp, "pos": b["pos"], "cov": b["cov"], "nmod": b["nmod"], "in_win": (b["pos"] >= L.w_start) & (b["pos"] <= L.w_end)}))
pd.concat(out).to_csv(O + "/tracks_INTERNAL.csv", index=False); pd.DataFrame(meta).to_csv(O + "/tracks_loci.csv", index=False); print("STAGE40 DONE", sum(len(x) for x in out))
