#!/usr/bin/env python3
"""Stage 15: Fig 2 / Fig 3 panels from 12d + 14 tables. Env: F23_OUT, F23_EXPO (sum|long), F23_ETA. Panels: A funnel (+ not-assessable box), B replication fraction vs eta2 (with discovery count), C Detected/Confirmed by direction, D lead-SNP |r| with repeat for fine-mapped loci. Text 7/8 pt; aggregate locus counts only."""
import os, json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT = os.environ["F23_OUT"]; EXPO = os.environ.get("F23_EXPO", "sum"); ETA = float(os.environ.get("F23_ETA", "0.05")); FIG = "Fig 2" if EXPO == "sum" else "Fig 3 (gain)"
OD = OUT + "fig_" + EXPO + "_final/"; OKI = dict(blue="#0072B2", orange="#E69F00", green="#009E73", verm="#D55E00", grey="#999999")
plt.rcParams.update({"font.size": 7, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
st = pd.read_csv(OD + "funnel_steps.csv"); fl = pd.read_csv(OD + "final_loci.csv"); cur = pd.read_csv(OUT + "fig2_" + EXPO + "/eta2_curve.csv"); fj = json.load(open(OD + "funnel.json"))
T = pd.read_csv(OUT + "fig2_" + EXPO + "/locus_table.csv")
if EXPO == "long": cur = pd.DataFrame([dict(eta2_min=t, discovery=int((T.discovery & (T.sign == 1) & (T.eta2 >= t)).sum()), replicated=int((T.replicated & (T.sign == 1) & (T.eta2 >= t)).sum())) for t in cur.eta2_min]); cur["frac_replicated"] = cur.replicated / cur.discovery.replace(0, np.nan)
fig, ax = plt.subplots(1, 4, figsize=(8.0, 3.4), gridspec_kw=dict(width_ratios=[1.5, 1.1, 0.8, 0.9]))
a = ax[0]; y = np.arange(len(st))[::-1]; a.barh(y, st.n, color=OKI["blue"], height=0.7)
for yy, n in zip(y, st.n): a.text(n, yy, " %d" % n, va="center", fontsize=7)
a.set_yticks(y); a.set_yticklabels([s.replace(" (", "\n(") if len(s) > 28 else s for s in st.step], fontsize=6); a.set_xscale("log"); a.set_xlabel("loci (log)"); a.set_title("A  Funnel", loc="left", fontweight="bold")
na = fj["not_assessable"]; NA_TXT = "Not assessable: " + ", ".join("%s %d" % (k.replace("_", " "), v) for k, v in na.items())
b = ax[1]; b.plot(cur.eta2_min, cur.frac_replicated, "-o", ms=3, color=OKI["green"]); b.set_ylim(0, 1.02); b.set_xlabel("eta2 minimum"); b.set_ylabel("fraction replicated", color=OKI["green"]); b.axvline(ETA, ls=":", color=OKI["grey"])
b2 = b.twinx(); b2.plot(cur.eta2_min, cur.discovery, "-s", ms=3, color=OKI["orange"]); b2.set_yscale("log"); b2.set_ylabel("discovery loci", color=OKI["orange"]); b.set_title("B  Replication vs eta2", loc="left", fontweight="bold")
c = ax[2]; k = fl[fl.detected | fl.confirmed] if len(fl) else fl
cnt = [[int(((fl.direction == d) & fl.detected).sum()) for d in ("gain", "loss")], [int(((fl.direction == d) & fl.confirmed).sum()) for d in ("gain", "loss")]]
w = 0.38; xs = np.arange(2); c.bar(xs - w / 2, cnt[0], w, color=OKI["blue"], label="Detected"); c.bar(xs + w / 2, cnt[1], w, color=OKI["verm"], label="Confirmed")
c.set_xticks(xs); c.set_xticklabels(["gain", "loss"]); c.set_ylabel("loci"); c.legend(frameon=False, loc="upper left"); c.set_ylim(0, max(max(cnt[0]), max(cnt[1]), 1) * 1.5); c.set_title("C  Fine-mapped", loc="left", fontweight="bold")
d = ax[3]; v = fl.lead_snp_r_repeat.abs().dropna(); d.hist(v, bins=np.linspace(0, 1, 21), color=OKI["grey"]); d.set_xlabel("|r| lead SNP vs repeat"); d.set_ylabel("loci"); d.set_title("D  Lead SNP", loc="left", fontweight="bold")
for aa in ax: aa.spines[["top", "right"]].set_visible(False)
b2.spines[["top"]].set_visible(False); fig.suptitle("%s: eta2 >= %.2f (provisional)" % (FIG, ETA), fontsize=8, y=1.02)
fig.tight_layout(w_pad=2.5); fig.text(0.02, -0.03, NA_TXT, fontsize=7); fig.savefig(OD + "fig_%s_panels.png" % EXPO, dpi=300, bbox_inches="tight"); fig.savefig(OD + "fig_%s_panels.pdf" % EXPO, bbox_inches="tight"); print("saved")
