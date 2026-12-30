"""Binned allele plot for the site, built exactly like the Fig 3 composed panels (46_compose_fig3_scan.py).
Per selected locus: common alleles (sample, at most 3000) and called long alleles are split into 7 log-spaced length bins below the cutoff and 7 above it (units = bp / motif length); each non-empty bin gives [bin centre in units, median window methylation, number of alleles, 1 if beyond the cutoff else 0].
No person or haplotype identifiers. Env: F3_CHAIN, BINS_JSON, SITE_OUT. Writes fig3_dotbins.json {bed_idx: {k: cutoff units, b: [[x, m, n, g], ...]}}."""
import os, json, numpy as np, pandas as pd
C = os.environ["F3_CHAIN"].rstrip("/") + "/"
B = json.load(open(os.environ["BINS_JSON"]))["loci"]; B = {l["bed_idx"]: l for l in B if l["selected"]}
cm = pd.read_csv(C + "common_cloud_INTERNAL.csv")[["bed_idx", "len_bp", "m"]].dropna(); ca = pd.read_csv(C + "cand_alleles_INTERNAL.csv")[["bed_idx", "len_bp", "m"]].dropna()
out = {}
for b, l in B.items():
    mot = len(l["motif"]); cl = cm[cm.bed_idx == b]; cd = ca[ca.bed_idx == b]
    if len(cl) > 3000: cl = cl.sample(3000, random_state=1)
    cutu = l["cutoff_bp"] / mot
    lo = cl[cl.len_bp / mot < cutu].assign(g=0); hi = cd.assign(g=1)
    a = pd.concat([lo, hi]); a = a.assign(u=a.len_bp / mot); a = a[a.u > 0]
    if len(a) < 2: continue
    lo_e = np.exp(np.linspace(np.log(a.u.min()), np.log(cutu), 7)); lo_e[-1] = cutu; hi_e = np.exp(np.linspace(np.log(cutu), np.log(a.u.max()) + 1e-6, 7)); hi_e[0] = cutu; ed = np.unique(np.concatenate([lo_e, hi_e]))  # edge at the cutoff exactly
    bins = []
    for k in range(len(ed) - 1):
        d = a[(a.u >= ed[k]) & (a.u < ed[k + 1])]
        if len(d) < 1: continue
        bins.append([round(float(np.sqrt(ed[k] * ed[k + 1])), 2), round(float(d.m.median()), 2), int(len(d)), int(np.sqrt(ed[k] * ed[k + 1]) >= cutu)])
    out[str(b)] = dict(k=round(cutu, 2), b=bins)
json.dump(out, open(os.path.join(os.environ["SITE_OUT"], "fig3_dotbins.json"), "w"), separators=(",", ":"))
print(len(out), "loci", sum(len(v["b"]) for v in out.values()), "bins")
