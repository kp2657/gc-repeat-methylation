"""38_controls_figure.py: supplementary figure for the literature (Jadhav) control loci present in the outlier universe: allele length vs window methylation, same style as the Fig 3 panels.
Env: F3_OUT (stage 32 outputs and figs/), F3_UNIV. Needs figs/jadhav_controls_status.csv (stage 36). Counts <= 20 shown as '<=20'. Output F3_OUT/figs/figS_controls_INTERNAL.png/pdf (person-level clouds, internal)."""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter, ScalarFormatter
O = os.environ["F3_OUT"]; FIG = O + "/figs/"
plt.rcParams.update({"font.size": 7, "axes.labelsize": 8, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
st = pd.read_csv(FIG + "jadhav_controls_status.csv"); calls = pd.read_csv(O + "/calls.csv").set_index("bed_idx")
cand = pd.read_csv(O + "/cand_alleles_INTERNAL.csv"); cloud = pd.read_csv(O + "/common_cloud_INTERNAL.csv")
MOT = pd.read_csv(os.environ["F3_UNIV"] + "/locus_table_ml2.tsv", sep="\t").set_index("new_index").ReferenceMotif.str.len()
pres = st[st.outlier.astype(str) == "True"].reset_index(drop=True); absent = st[st.bed_idx.isna()].name.tolist(); notout = st[st.bed_idx.notna() & (st.outlier.astype(str) != "True")].name.tolist()
n = len(pres) + 1; nc = 4; nr = int(np.ceil(n / nc)); fig, axs = plt.subplots(nr, nc, figsize=(11, 2.6 * nr)); axs = axs.ravel()
def m(v): return "<=20" if v <= 20 else str(int(v))
for ax, (_, r) in zip(axs, pres.iterrows()):
    b = int(r.bed_idx); c = cloud[(cloud.bed_idx == b) & (cloud.len_bp > 0)]; k = cand[(cand.bed_idx == b) & (cand.len_bp > 0)]; cl = calls.loc[b]; p5, p95, w = cl.p5, cl.p95, cl.w
    ax.axhspan(p5, p95, color="#DDDDDD", alpha=0.6, lw=0); ax.scatter(c.len_bp / MOT[b], c.m, s=2, c="#8C8C8C", alpha=0.25, lw=0, rasterized=True)
    g = k[k.gain]; ax.scatter(k[~k.gain].len_bp / MOT[b], k[~k.gain].m, s=3, c="#B3B3B3", alpha=0.5, lw=0); ax.scatter(g.len_bp / MOT[b], g.m, s=8, c="#009E73", lw=0)
    ax.axhline(p95 + w, ls="--", c="k", lw=0.6); ax.set_xscale("log"); ax.xaxis.set_minor_formatter(NullFormatter()); ax.xaxis.set_major_formatter(ScalarFormatter()); ax.set_ylim(-0.02, 1.02)
    ax.set_title("%s: %s" % (r["name"], ("called gain (%s alleles)" % m(len(g))) if str(r.call_gain) == "True" else "not called (< 3 gain alleles)"), loc="left", fontsize=7, pad=3); ax.spines[["top", "right"]].set_visible(False)
    ax.set_xlabel("allele length (repeat units, log)", labelpad=1); ax.set_ylabel("window methylation", labelpad=1)
ax = axs[len(pres)]; ax.axis("off"); ax.text(0, 1, "Not in the universe:\n" + ", ".join(absent) + "\n\nNot an outlier locus:\n" + (", ".join(notout) if notout else "none") + "\n\nGrey cloud: common alleles (<= locus p90);\nband: p5-p95 of common alleles;\ndashed: p95 + w; green: called gain alleles.", va="top", fontsize=7)
for ax in axs[len(pres) + 1:]: ax.axis("off")
fig.tight_layout(); fig.savefig(FIG + "figS_controls_INTERNAL.png", dpi=300); fig.savefig(FIG + "figS_controls_INTERNAL.pdf"); print("saved", len(pres), absent, notout)
