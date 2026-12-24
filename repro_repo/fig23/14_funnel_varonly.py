#!/usr/bin/env python3
"""Stage 14: funnel + final locus table per figure from 12d (discovery/replication/eta2) and 13 (fine-mapping).
Env: F23_OUT, F23_EXPO (sum=Fig 2, long=Fig 3), F23_ETA (min eta2; user decision pending, provisional 0.05), F23_GAIN_ONLY (Fig 3: 1).
Writes F23_OUT/fig_<expo>_final/funnel.json, funnel_steps.csv, final_loci.csv, not_assessable.csv. Locus-level only (no person-level data)."""
import os, glob, json, numpy as np, pandas as pd
OUT = os.environ["F23_OUT"]; EXPO = os.environ.get("F23_EXPO", "sum"); ETA = float(os.environ.get("F23_ETA", "0.05")); GAIN = os.environ.get("F23_GAIN_ONLY", "0") == "1"; FMP = float(os.environ.get("F23_FM_PIP", "0.95"))
OD = OUT + "fig_" + EXPO + "_varonly_final/"; os.makedirs(OD, exist_ok=True)
T = pd.read_csv(OUT + "fig2_" + EXPO + "_varonly/locus_table.csv"); mp = pd.read_csv(OUT + "locus_packed_map.csv")
U = mp[mp.variable.astype(bool)]
fs = glob.glob(OUT + "finemap_" + EXPO + "/*.csv"); F = pd.concat([pd.read_csv(f) for f in fs]) if fs else pd.DataFrame(columns=["bed_idx"])
F = F.rename(columns={"status": "fm_status", "n": "fm_n"})
D = U[["bed_idx", "chrom", "start", "end"]].merge(T.drop(columns=["chrom"]), on="bed_idx", how="left").merge(F, on="bed_idx", how="left")
D["direction"] = np.where(D.sign == 1, "gain", np.where(D.sign == -1, "loss", ""))
na = D[(D.status != "ok") | (D.n_testable.fillna(0) < 1)].copy()
na["reason"] = np.where(na.status.isna(), "no_methylation_data", np.where(na.status != "ok", na.status, "no_testable_ancestry"))
D["detected"] = D.susie_pip_repeat > 0.95; from cond_rule import confirm, LABEL
D["confirmed"], D["cond_q"] = confirm(D)
keep = D.copy()
if GAIN: keep = keep[keep.sign == 1]
steps = [("universe loci", len(U)), ("assessable (window + >=1 testable ancestry)", int(((D.status == "ok") & (D.n_testable >= 1)).sum())),
         ("discovery BH q<0.05", int(D.discovery.fillna(False).sum())), ("replicated", int(D.replicated.fillna(False).sum()))]
if GAIN: steps.append(("gain direction", int((keep.replicated.fillna(False)).sum())))
k2 = keep[keep.replicated.fillna(False) & (keep.eta2 >= ETA)]
steps += [("eta2 >= %.3f" % ETA, len(k2)), ("fine-mapped", int(k2.susie_pip_repeat.notna().sum())), ("Detected (SuSiE PIP>0.95)", int(k2.detected.sum())), ("Confirmed (+lead-SNP conditioning)", int(k2.confirmed.sum()))]
pd.DataFrame(steps, columns=["step", "n"]).to_csv(OD + "funnel_steps.csv", index=False)
k2.to_csv(OD + "final_loci.csv", index=False); na.to_csv(OD + "not_assessable.csv", index=False)
json.dump(dict(steps=steps, eta=ETA, gain_only=GAIN, direction_counts_confirmed=k2[k2.confirmed].direction.value_counts().to_dict(), not_assessable=na.reason.value_counts().to_dict()), open(OD + "funnel.json", "w"), indent=1, default=int)
print(pd.DataFrame(steps, columns=["step", "n"]).to_string(index=False)); print(k2[k2.confirmed].direction.value_counts().to_dict(), na.reason.value_counts().to_dict())
