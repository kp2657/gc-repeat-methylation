# SUPERSEDED rule (SuSiE + FINEMAP). Final rule = SuSiE + lead-SNP conditioning, see fig23/cond_rule.py. Not part of run_fig23_varonly_p50.sh.
"""37_compose_fig3_full.py: composed Fig 3 (called alleles, autosomal outlier loci). Env: F3_OUT (stage 32 outputs), F23_OUT, F3_UNIV (dir with locus_table_ml2.tsv), F23_FIG1_OUT.
A funnel gain/loss | B AFF3 | C LINGO3 | D overlap with Fig 2 Confirmed | E, F extra example loci (most called alleles among Confirmed, one gain one loss)
G volcano | H repeat PIP vs lead-SNP PIP | I genomic-element and J motif enrichment (Confirmed gain+loss vs all outlier loci with a window; * BH q < 0.05).
Allele panels: grey cloud = common alleles (<= p90), band = p5-p95 of common-allele window methylation, dashed = p95 + w (gain) or p5 - w (loss), coloured = called alleles.
Counts <= 20 are shown as '<=20'. Output: F3_OUT/figs/fig3_full_INTERNAL.png/pdf (INTERNAL: allele clouds are person-level)."""
import os, sys, glob, numpy as np, pandas as pd, matplotlib
from matplotlib.ticker import NullFormatter, ScalarFormatter
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/../fig23"); import lib_panels as LP
O = os.environ["F3_OUT"]; F = os.environ["F23_OUT"]; FIG = O + "/figs/"; os.makedirs(FIG, exist_ok=True); K = LP.OKI
F1 = os.environ.get("F23_FIG1_OUT", os.path.expanduser("~/fig1_run/out/fig1/"))
GAIN, LOSS = "#009E73", "#CC79A7"; CD = {"gain": GAIN, "loss": LOSS}
plt.rcParams.update({"font.size": 7, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
steps = {d: pd.read_csv(F + "/fig_called%s_final/funnel_steps.csv" % d).set_index("step").n for d in ("gain", "loss")}
fin = {d: pd.read_csv(F + "/fig_called%s_final/final_loci.csv" % d) for d in ("gain", "loss")}
lt = pd.read_csv(os.environ["F3_UNIV"] + "/locus_table_ml2.tsv", sep="\t").rename(columns={"new_index": "bed_idx"}).merge(pd.read_csv(F1 + "locus_catalog_features.csv")[["LocusId", "GencodeGeneName"]], on="LocusId", how="left").set_index("bed_idx")
MOT = lt.ReferenceMotif.str.len(); en = pd.read_csv(F + "/feat_f3_both/enrichment_INTERNAL.csv")
cand = pd.read_csv(O + "/cand_alleles_INTERNAL.csv"); cloud = pd.read_csv(O + "/common_cloud_INTERNAL.csv")
f2 = pd.read_csv(F + "/fig_sum_final/final_loci.csv"); c2 = set(f2.loc[f2.confirmed.astype(bool), "bed_idx"].astype(int))
conf = {d: set(fin[d].loc[fin[d].confirmed.astype(bool), "bed_idx"].astype(int)) for d in fin}
def m(n): return "<=20" if n <= 20 else "{:,}".format(int(n))
def let(ax, s): ax.text(-0.02, 1.07, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")
def called(ax, b, d, title):
    c = cloud[(cloud.bed_idx == b) & (cloud.len_bp > 0)]; k = cand[(cand.bed_idx == b) & (cand.len_bp > 0)]; p5, p95, w = k.p5.iloc[0], k.p95.iloc[0], k.w.iloc[0]
    ax.axhspan(p5, p95, color="#DDDDDD", alpha=0.6, lw=0); ax.scatter(c.len_bp / MOT[b], c.m, s=2, c="#8C8C8C", alpha=0.25, lw=0, rasterized=True)
    n = k[k[d]]; r = k[~k[d]]; ax.scatter(r.len_bp / MOT[b], r.m, s=3, c="#B3B3B3", alpha=0.5, lw=0); ax.scatter(n.len_bp / MOT[b], n.m, s=8, c=CD[d], lw=0)
    ax.axhline(p95 + w if d == "gain" else p5 - w, ls="--", c="k", lw=0.6); ax.set_xscale("log"); ax.xaxis.set_minor_formatter(NullFormatter()); ax.xaxis.set_major_formatter(ScalarFormatter()); ax.set_ylim(-0.02, 1.02); ax.set_xlabel("allele length (repeat units, log)", labelpad=2); ax.set_ylabel("window methylation", labelpad=2)
    ax.set_title(title % m(len(n)), loc="left", fontsize=7, pad=3); ax.spines[["top", "right"]].set_visible(False)
def gname(b): g = lt.loc[b, "GencodeGeneName"]; return g if isinstance(g, str) else "intergenic"
def best(d, skip):
    q = cand[cand[d] & cand.bed_idx.isin(conf[d]) & ~cand.bed_idx.isin(skip)].copy(); q["u"] = np.round(q.len_bp / q.bed_idx.map(MOT))
    g = q.groupby("bed_idx").agg(n=("u", "size"), nu=("u", "nunique")); g = g[(g.n > 20) & (g.nu >= 5)].sort_values("n", ascending=False); return int(g.index[0])
fig = plt.figure(figsize=(11, 12.2)); gs = GridSpec(3, 1, figure=fig, height_ratios=[1, 1, 1.35], hspace=0.42, left=0.15, right=0.985, top=0.975, bottom=0.05)
r0 = GridSpecFromSubplotSpec(1, 4, subplot_spec=gs[0], width_ratios=[2.1, 1, 1, 1], wspace=0.5); r1 = GridSpecFromSubplotSpec(1, 4, subplot_spec=gs[1], wspace=0.42); r2 = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[2], wspace=0.28)
a = fig.add_subplot(r0[0]); keys = ["assessable (window + >=1 testable ancestry)", "discovery BH q<0.05", "replicated", "Detected (SuSiE PIP>0.95)", "Confirmed (+FINEMAP PIP>0.5)"]
lab = ["called (testable)", "discovery BH q<0.05", "replicated", "Detected\n(SuSiE PIP>0.95)", "Confirmed\n(+FINEMAP PIP>0.5)"]; y = np.arange(len(keys))[::-1]
for d, off in (("gain", 0.2), ("loss", -0.2)):
    v = [steps[d].get(x, np.nan) for x in keys]; a.barh(y + off, v, height=0.38, color=CD[d], label=d)
    for yy, vv in zip(y + off, v): a.text(vv + 2, yy, m(vv), va="center", fontsize=7)
a.set_yticks(y); a.set_yticklabels(lab, fontsize=6); a.set_xlim(0, 150); a.set_xlabel("loci", labelpad=2); a.legend(frameon=False, fontsize=7, loc="lower right"); a.spines[["top", "right"]].set_visible(False); let(a, "A")
for i, (b, nm) in enumerate(((12226, "AFF3"), (85918, "LINGO3"))):
    ax = fig.add_subplot(r0[1 + i]); called(ax, b, "gain", nm + " (" + lt.loc[b, "ReferenceMotif"] + "): %s called gain alleles"); let(ax, "BC"[i])
ov = {d: (len(conf[d] & c2), len(conf[d] - c2)) for d in conf}
ax = fig.add_subplot(r0[3])
for i, d in enumerate(("gain", "loss")):
    ax.bar(i - 0.2, ov[d][0], 0.38, color=K["blue"], label="also Confirmed in Fig 2" if i == 0 else None); ax.bar(i + 0.2, ov[d][1], 0.38, color=K["grey"], label="Fig 3 only" if i == 0 else None)
ax.set_xticks([0, 1]); ax.set_xticklabels(["gain", "loss"]); ax.set_ylabel("Confirmed loci"); ax.set_ylim(0, 1.35 * max(max(v) for v in ov.values())); ax.legend(frameon=False, fontsize=6, loc="upper right"); ax.spines[["top", "right"]].set_visible(False); let(ax, "D")
skip = {12226, 85918}; eg = best("gain", skip); el = best("loss", skip | {eg})
for i, (b, d) in enumerate(((eg, "gain"), (el, "loss"))):
    ax = fig.add_subplot(r1[i]); called(ax, b, d, gname(b) + " (" + str(lt.loc[b, "chrom"]) + "): %s called " + d + " alleles"); let(ax, "EF"[i])
g = fig.add_subplot(r1[2]); tt = []
for d in ("gain", "loss"):
    T = pd.read_csv(F + "/fig2_called%s/locus_table.csv" % d); T = T[T.status == "ok"].merge(fin[d][["bed_idx", "confirmed"]], on="bed_idx", how="left"); T["dir"] = d; tt.append(T)
tt = pd.concat(tt); tt["x"] = tt.sign * np.sqrt(tt.eta2.clip(lower=0)); tt["yv"] = -np.log10(tt.meta_p.clip(lower=1e-30)); tt["cf"] = tt.confirmed.fillna(False).astype(bool)
for d in ("gain", "loss"):
    q = tt[tt["dir"] == d]; g.scatter(q[~q.cf].x, q[~q.cf].yv, s=6, c="#BBBBBB", linewidths=0); g.scatter(q[q.cf].x, q[q.cf].yv, s=7, c=CD[d], linewidths=0, label=d + " Confirmed")
g.set_xlabel("signed sqrt(eta2)", labelpad=2); g.set_ylabel("-log10 meta-analysis p", labelpad=2); g.legend(frameon=False, fontsize=6, loc="upper left"); g.spines[["top", "right"]].set_visible(False); let(g, "G")
h = fig.add_subplot(r1[3])
for d in ("gain", "loss"):
    q = fin[d].dropna(subset=["susie_pip_repeat", "lead_snp_pip"]); h.scatter(q.lead_snp_pip, q.susie_pip_repeat, s=6, c=np.where(q.confirmed.astype(bool), CD[d], "#BBBBBB"), linewidths=0)
h.axhline(0.95, ls=":", color=K["grey"]); h.set_xlabel("lead SNP PIP", labelpad=2); h.set_ylabel("repeat SuSiE PIP", labelpad=2); h.spines[["top", "right"]].set_visible(False); let(h, "H")
ei = en[(en.group.isin(["Genomic element", "CpG island", "TSS"])) | ((en.group == "Motif") & (en.feature == "contains CpG"))].reset_index(drop=True)
lab_i = [(g_ + ": " + f_) if g_ in ("CpG island", "TSS") else (f_ if g_ == "Genomic element" else "motif contains CpG") for g_, f_ in zip(ei.group, ei.feature)]
em = en[en.group.isin(["Motif size"]) | ((en.group == "Motif") & (en.feature != "contains CpG"))].reset_index(drop=True)
lab_m = [("motif " + f_) if g_ == "Motif size" else f_ for g_, f_ in zip(em.group, em.feature)]
for j, (df_, lb, ttl, ltr) in enumerate([(ei, lab_i, "Genomic element", "I"), (em, lab_m, "Repeat motif", "J")]):
    sp = GridSpecFromSubplotSpec(1, 2, subplot_spec=r2[j], width_ratios=[1.3, 1], wspace=0.06); axb = fig.add_subplot(sp[0]); axf = fig.add_subplot(sp[1])
    LP.draw_enrichment(axb, axf, df_, lb, np.array([GAIN] * len(df_))); axb.set_title(ttl, fontsize=8, loc="left", pad=4); let(axb, ltr)
    if j == 0: axb.legend(frameon=False, fontsize=6, loc="upper right")
fig.text(0.02, 0.006, "Called alleles: window methylation beyond p95 + w (gain) or p5 - w (loss) of common alleles (<= locus p90 length), >= 3 per locus.\nConfirmed = replicated, SuSiE PIP > 0.95 and FINEMAP PIP > 0.5. Enrichment: Confirmed gain+loss vs all outlier loci with a window; Fisher exact, * BH q < 0.05. Counts <= 20 masked. Autosomes.", fontsize=6)
fig.savefig(FIG + "fig3_full_INTERNAL.png", dpi=300); fig.savefig(FIG + "fig3_full_INTERNAL.pdf"); print("saved", FIG + "fig3_full_INTERNAL.png", eg, el)
