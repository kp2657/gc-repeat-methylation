"""Ancestry-split methylation curves for the two Fig 2 example loci (aggregate only).

For each example locus: mean window methylation by total repeat units, separately for each genetic-ancestry group,
levels with >= 20 people only (same rule as Fig 2 D, E). Output: SITE_OUT/fig2_ancestry.json

Env: F3_UNIV (universe_ml2_inputs dir), F23_OUT (locked Fig 2/3 out dir; persons_analysis.csv, final_sumvo_*.csv)
     SITE_OUT (output dir). Examples: bed_idx 40052 (CCCCG repeat, locked example) and the top-eta2 confirmed loss locus (same pick rule as the Fig 2 composer).
"""
import os, sys, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "fig23")); import lib_panels as LP
U = os.environ["F3_UNIV"].rstrip("/") + "/"; OUT = os.environ["F23_OUT"]; SITE = os.environ["SITE_OUT"]; MINN = 20
lt = pd.read_csv(U + "locus_table_ml2.tsv", sep="\t").set_index("new_index")
fl = pd.read_csv(OUT + "fig_sum_varonly_final/final_loci.csv"); conf = fl[fl.confirmed.astype(bool)]
fl["direction"] = np.where(fl.sign > 0, "gain", "loss"); fl = fl.set_index("bed_idx")
def pick(sign):  # same rule as 18_compose_fig2_varonly.py: top-eta2 confirmed locus of that sign with >= 5 pooled length levels
    c = conf[conf.sign == sign].sort_values("eta2", ascending=False).head(12)
    for _, r in c.iterrows():
        Lx, wm = LP.load_example_data(OUT, "sum", int(r.bed_idx), int(r.w_start), int(r.w_end)); mot = len(str(lt.loc[int(r.bed_idx), "ReferenceMotif"]))
        if len(LP.level_means(np.round(Lx / mot), wm)) >= 5: return int(r.bed_idx)
    return int(r.bed_idx)
beds = [40052, pick(-1.0)]
pers = pd.read_csv(OUT + "persons_analysis.csv"); anc = pers.anc.astype(str).str.lower().values
res = []
for b in beds:
    r = fl.loc[b]; Lx, wm = LP.load_example_data(OUT, "sum", int(b), int(r.w_start), int(r.w_end))
    assert len(Lx) == len(anc), (len(Lx), len(anc))
    mot = len(str(lt.loc[b, "ReferenceMotif"])); x = np.round(np.asarray(Lx, float) / mot); y = np.asarray(wm, float)
    d = dict(bed_idx=int(b), chrom=str(lt.loc[b, "chrom"]), start=int(lt.loc[b, "start_0based"]), end=int(lt.loc[b, "end_1based"]), motif=str(lt.loc[b, "ReferenceMotif"]), direction=str(r.direction), unit="repeat units (total)", groups={})
    for a in ["afr", "eur", "amr", "eas", "sas"]:
        ok = (anc == a) & np.isfinite(x) & np.isfinite(y)
        lv, inv = np.unique(x[ok], return_inverse=True); n = np.bincount(inv); m = np.bincount(inv, weights=y[ok]) / n
        sd = np.sqrt(np.bincount(inv, weights=(y[ok] - m[inv]) ** 2) / np.maximum(n - 1, 1)); k = n >= MINN
        d["groups"][a] = dict(n_people=int(ok.sum()), levels=[[float(u), round(float(mu), 4), round(float(s / np.sqrt(c)), 4), int(c)] for u, mu, s, c in zip(lv[k], m[k], sd[k], n[k])])
    res.append(d)
os.makedirs(SITE, exist_ok=True)
json.dump(dict(note="mean methylation by total repeat units per ancestry group; levels with >= 20 people", loci=res), open(os.path.join(SITE, "fig2_ancestry.json"), "w"), separators=(",", ":"))
print([(d["bed_idx"], d["chrom"], d["start"], d["motif"], {k: (v["n_people"], len(v["levels"])) for k, v in d["groups"].items()}) for d in res])
