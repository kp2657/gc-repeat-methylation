# SUPERSEDED rule (SuSiE + FINEMAP). Final rule = SuSiE + lead-SNP conditioning, see fig23/cond_rule.py. Not part of run_fig23_varonly_p50.sh.
#!/usr/bin/env python3
"""Fig 3 stage 43: trace every autosomal repeat locus to one outcome.
Env: F3_OUT (chain folder: f1cut_per_locus.csv, trgt_read_flag.csv, calls.csv, cand_alleles_INTERNAL.csv),
F23_OUT (locus_packed_map.csv, fig2_dyn{gain,loss}/locus_table.csv, fig_dyn{gain,loss}_final/final_loci.csv), F3_WIN (windows_long.csv), F3_UNIV_BED (optional).
Out: F3_OUT/locus_outcomes.csv (one row per locus in the universe), locus_outcomes_summary.csv (counts)."""
import os, numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
E = os.environ; C = E["F3_OUT"].rstrip("/") + "/"; O = E["F23_OUT"].rstrip("/") + "/"
mp = pd.read_csv(O + "locus_packed_map.csv"); win = pd.read_csv(E["F3_WIN"])
f1 = pd.read_csv(C + "f1cut_per_locus.csv"); fl = pd.read_csv(C + "trgt_read_flag.csv"); cl = pd.read_csv(C + "calls.csv")
ca = pd.read_csv(C + "cand_alleles_INTERNAL.csv"); ca = ca[ca.gain.notna()]
ca = ca[ca.common_person == 0].copy(); ca["mf"] = ca["nmod"] / ca["cov"]
ca["a95"] = ca.mf > ca.p95; ca["b5"] = ca.mf < ca.p5
g = ca.groupby("bed_idx").agg(ng=("gain", "sum"), nl=("loss", "sum"), na=("a95", "sum"), nb=("b5", "sum"), med=("mf", "median"), p5=("p5", "first"), p95=("p95", "first"))
dyn = {}
for d in ("gain", "loss"):
    lt = pd.read_csv(O + "fig2_dyn%s/locus_table.csv" % d, usecols=["bed_idx", "status"])
    fin = pd.read_csv(O + "fig_dyn%s_final/final_loci.csv" % d)
    cf = set(fin.bed_idx[fin.confirmed.astype(bool)]) if "confirmed" in fin else set()
    dyn[d] = (set(lt.bed_idx[lt.status == "ok"]), set(fin.bed_idx), cf)
U = sorted(set(mp.bed_idx) | set(f1.bed_idx) | set(cl.bed_idx))
t = pd.DataFrame({"bed_idx": U})
t["fig1_outlier"] = t.bed_idx.isin(f1.bed_idx)
t = t.merge(fl[["bed_idx", "flagged"]], how="left").merge(cl[["bed_idx", "n_cand", "gain_feasible", "loss_feasible"]], how="left").merge(g.reset_index(), how="left")
t["flagged"] = t.flagged.fillna(False).astype(bool)
for d in ("gain", "loss"):
    a, f, c = dyn[d]
    t["dyn_tested_" + d] = t.bed_idx.isin(a); t["dyn_passed_" + d] = t.bed_idx.isin(f); t["dyn_confirmed_" + d] = t.bed_idx.isin(c)
t["in_pack_map"] = t.bed_idx.isin(mp.bed_idx); t["in_window"] = t.bed_idx.isin(win.bed_idx)
def outcome(r):
    if not r.fig1_outlier: return "00 not a Fig 1 outlier locus"
    if r.dyn_confirmed_gain or r.dyn_confirmed_loss: return "90 Confirmed (SuSiE and FINEMAP)"
    if r.dyn_tested_gain or r.dyn_tested_loss:
        if r.dyn_passed_gain or r.dyn_passed_loss: return "80 tested, passed discovery/replication, not Confirmed"
        return "70 tested, failed discovery or replication"
    if not r.in_pack_map: return "11 not assessable: no packed methylation data"
    if not r.in_window: return "12 not assessable: no shared CpG window"
    if r.flagged: return "13 excluded: TRGT and reads disagree"
    if pd.isna(r.n_cand): return "14 not assessable: not in caller"
    if r.n_cand == 0: return "21 no read-supported candidate allele"
    if (r.ng or 0) >= 1 or (r.nl or 0) >= 1: return "31 1-2 called outlier alleles (below 3)"
    if r.n_cand < 3: return "22 1-2 candidate alleles (below 3)"
    if not r.gain_feasible and not r.loss_feasible: return "41 >=3 candidates, band cannot be exceeded"
    if (r.na or 0) >= 3 or (r.nb or 0) >= 3: return "42 >=3 candidates, shifted but under one band width"
    return "43 >=3 candidates, methylation inside common band"
t["outcome"] = t.apply(outcome, axis=1)
t.to_csv(C + "locus_outcomes.csv", index=False)
s = t.outcome.value_counts().sort_index().rename_axis("outcome").reset_index(name="loci"); s.to_csv(C + "locus_outcomes_summary.csv", index=False)
print(s.to_string(index=False)); print("total", len(t), "outliers", int(t.fig1_outlier.sum()))
