"""20_final_sets.py: writes the final-locus and background files that the enrichment (16_features.py) and composer (46, 18, 19) stages read.
Env: F23_OUT (out dir). F23_PART = f3 | sum | bg | all (default all).
 f3 : Fig 3 final set = replicated candidates with SuSiE PIP > 0.95 AND lead-SNP-conditioned effect (cond_rule.confirm)  -> finemap_f3tw_final_both095.csv, final_f3tw_gain.csv / _loss.csv (split by sign of the effect)
 sum: Fig 2 variable-only confirmed loci split by direction (from stage 14_funnel_varonly final_loci.csv) -> final_sumvo_gain.csv / _loss.csv
 bg : enrichment backgrounds -> bg_f3tw_scored.csv (status ok in the Fig 3 table), bg_sum_varonly_scored.csv (all variable loci of the Fig 2 table), bg_all_screened.csv (all screened repeats)"""
import os, sys, glob, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/../config")
OUT = os.environ["F23_OUT"]; PART = os.environ.get("F23_PART", "all"); PIP = 0.95
def rd(d): return pd.concat([pd.read_csv(f) for f in sorted(glob.glob(OUT + d + "/*.csv")) if os.path.getsize(f) > 2], ignore_index=True)
if PART in ("f3", "all"):
    T = pd.read_csv(OUT + "fig2_f3tw/locus_table.csv"); F = rd("finemap_f3tw")
    keep = ["bed_idx", "chrom", "sign", "stat", "eta2", "p", "q_disc", "replicated", "cutoff", "n_carriers"]
    M = F.merge(T[keep], on="bed_idx", how="left")
    from cond_rule import confirm
    M["confirmed"], M["cond_q"] = confirm(M); M = M[M.confirmed].copy(); M["final"] = True
    MINEFF = float(os.environ.get("F3_MIN_EFFECT", 0))  # effect floor: |mean window methylation of exposed minus unexposed persons| >= MINEFF, same direction as the call (0 = off)
    if MINEFF > 0:
        dl = pd.read_csv(os.environ["F3_OUT"].rstrip("/") + "/f3tw_all_delta.csv").set_index("bed_idx").delta
        M["delta"] = M.bed_idx.map(dl); M = M[(M.delta.abs() >= MINEFF) & (np.sign(M.delta) == np.sign(M.sign))].copy()
    if os.environ.get("F3_ABOVE_MODE", "0") == "1":  # cutoff must lie above the locus mode of person-max allele length (exposed group cannot be the typical allele)
        L = np.load(OUT + "len_f3mx.npy", mmap_mode="r"); mpm = pd.read_csv(OUT + "locus_packed_map.csv"); rw = {int(b): i for i, b in enumerate(mpm.bed_idx)}
        def modal(b):
            v = np.asarray(L[rw[int(b)]], dtype=np.float32); v = np.round(v[np.isfinite(v)]); u, c = np.unique(v, return_counts=True); return u[c.argmax()] if len(u) else np.nan
        M["mode_len"] = M.bed_idx.map(modal); M = M[M.cutoff > M.mode_len].copy()
    M = M.sort_values("bed_idx").reset_index(drop=True)
    M.to_csv(OUT + "finemap_f3tw_final_both095.csv", index=False)
    M[M.sign > 0].to_csv(OUT + "final_f3tw_gain.csv", index=False); M[M.sign < 0].to_csv(OUT + "final_f3tw_loss.csv", index=False)
    print("f3 final", len(M), "gain", int((M.sign > 0).sum()), "loss", int((M.sign < 0).sum()))
if PART in ("sum", "all"):
    L = pd.read_csv(OUT + "fig_sum_varonly_final/final_loci.csv"); C = L[L.confirmed.astype(bool)]
    C[C.direction == "gain"].to_csv(OUT + "final_sumvo_gain.csv", index=False); C[C.direction == "loss"].to_csv(OUT + "final_sumvo_loss.csv", index=False)
    print("sum confirmed", len(C), "gain", int((C.direction == "gain").sum()), "loss", int((C.direction == "loss").sum()))
if PART in ("bg", "all"):
    from config_inputs import W
    T3 = pd.read_csv(OUT + "fig2_f3tw/locus_table.csv"); V = pd.read_csv(OUT + "fig2_sum_varonly/locus_table.csv")
    lt = pd.read_csv(W + "pilot/universe_ml2_inputs/locus_table_ml2.tsv", sep="\t")
    pd.DataFrame({"bed_idx": T3.loc[T3.status == "ok", "bed_idx"].values}).to_csv(OUT + "bg_f3tw_scored.csv", index=False)
    pd.DataFrame({"bed_idx": V.bed_idx.values}).to_csv(OUT + "bg_sum_varonly_scored.csv", index=False)
    pd.DataFrame({"bed_idx": np.arange(len(lt))}).to_csv(OUT + "bg_all_screened.csv", index=False)
    print("bg", int((T3.status == "ok").sum()), len(V), len(lt))
