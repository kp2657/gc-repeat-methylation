# SUPERSEDED rule (SuSiE + FINEMAP). Final rule = SuSiE + lead-SNP conditioning, see fig23/cond_rule.py. Not part of run_fig23_varonly_p50.sh.
"""17_compose_fig2.py: composed Fig 2 (autosomal, sum of allele lengths). Env: F23_OUT, F23_FIG1_OUT (default ~/fig1_run/out/fig1/), F23_ETA (default 0.05).
Panels: A funnel | B, C example loci (best eta2 among Confirmed, one up, one down; levels with > 20 persons) | D replication vs eta2
        E volcano (signed sqrt eta2 vs -log10 meta p) | F repeat PIP vs lead-SNP PIP | G |r| lead SNP | H Detected/Confirmed by direction
        I genomic-element and J motif enrichment (Confirmed vs other tested; * BH q < 0.05).
Reads stage 12d/13/14/16 outputs; example data via lib_panels (cached per locus in OUT/examples_sum/)."""
import os, sys, json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, HERE + "/../config")
import lib_panels as LP
from config_inputs import W
OUT = os.environ["F23_OUT"]; ETA = float(os.environ.get("F23_ETA", "0.05")); F1 = os.environ.get("F23_FIG1_OUT", os.path.expanduser("~/fig1_run/out/fig1/"))
OD = OUT + "fig_sum_final/"; EX = OUT + "examples_sum/"; os.makedirs(EX, exist_ok=True); K = LP.OKI
plt.rcParams.update({"font.size": 7, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
st = pd.read_csv(OD + "funnel_steps.csv"); fl = pd.read_csv(OD + "final_loci.csv"); fj = json.load(open(OD + "funnel.json")); cur = pd.read_csv(OUT + "fig2_sum/eta2_curve.csv"); T = pd.read_csv(OUT + "fig2_sum/locus_table.csv")
en = pd.read_csv(OUT + "feat_sum/enrichment_INTERNAL.csv")
lt = pd.read_csv(W + "pilot/universe_ml2_inputs/locus_table_ml2.tsv", sep="\t").rename(columns={"new_index": "bed_idx"}); cat = pd.read_csv(F1 + "locus_catalog_features.csv")
lt = lt.merge(cat[["LocusId", "GencodeGeneName"]], on="LocusId", how="left").set_index("bed_idx")
conf = fl[fl.confirmed.astype(bool)].copy()
def pick(sign):
    c = conf[conf.sign == sign].sort_values("eta2", ascending=False).head(int(os.environ.get("F23_NCAND", "12")))
    for _, r in c.iterrows():
        fn = EX + "%d.csv" % r.bed_idx
        if os.path.exists(fn): g = pd.read_csv(fn)
        else:
            L, wm = LP.load_example_data(OUT, "sum", int(r.bed_idx), int(r.w_start), int(r.w_end)); mot = len(str(lt.loc[int(r.bed_idx), "ReferenceMotif"]))
            g = LP.level_means(np.round(L / mot), wm); g.to_csv(fn, index=False)
        if len(g) >= 5: return r, g
    return r, g
exs = [pick(1.0), pick(-1.0)]
fig = plt.figure(figsize=(11, 12.2)); gs = GridSpec(3, 1, figure=fig, height_ratios=[1, 1, 1.35], hspace=0.42, left=0.15, right=0.985, top=0.975, bottom=0.05)
r0 = GridSpecFromSubplotSpec(1, 4, subplot_spec=gs[0], width_ratios=[2.1, 1, 1, 1], wspace=0.5); r1 = GridSpecFromSubplotSpec(1, 4, subplot_spec=gs[1], wspace=0.42); r2 = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[2], wspace=0.28)
def let(ax, s): ax.text(-0.02, 1.07, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")
# A funnel
a = fig.add_subplot(r0[0]); y = np.arange(len(st))[::-1]; a.barh(y, st.n, color=K["blue"], height=0.7)
for yy, n in zip(y, st.n): a.text(n, yy, " {:,}".format(int(n)), va="center", fontsize=7)
a.set_yticks(y); a.set_yticklabels([s.replace(" (", "\n(") for s in st.step], fontsize=6); a.set_xscale("log"); a.set_xlim(100, 90000); a.set_xlabel("loci (log scale)", labelpad=2); a.spines[["top", "right"]].set_visible(False); let(a, "A")
na = fj["not_assessable"]; a.text(0, -0.28, "Not assessable: " + ", ".join("%s %d" % (k.replace("_", " "), v) for k, v in na.items()), transform=a.transAxes, fontsize=6)
# B, C examples
for i, (r, g) in enumerate(exs):
    ax = fig.add_subplot(r0[1 + i]); gene = lt.loc[int(r.bed_idx), "GencodeGeneName"]; mo = lt.loc[int(r.bed_idx), "ReferenceMotif"]
    ax.errorbar(g.x, g["mean"], yerr=1.96 * g.se, fmt="o", ms=3, color=K["verm"] if r.sign > 0 else K["blue"], elinewidth=0.8, capsize=0)
    ax.set_xlabel("total repeat length (units)", labelpad=2); ax.set_ylabel("window methylation", labelpad=2)
    ax.set_title("%s (%s)  %s:%s\n%s  eta2 %.2f" % (gene if isinstance(gene, str) else "intergenic", mo, r.chrom, "{:,}".format(int(r.start)), "length-up" if r.sign > 0 else "length-down", r.eta2), fontsize=7, loc="left", pad=3)
    ax.spines[["top", "right"]].set_visible(False); let(ax, "BC"[i])
# D replication vs eta2
d = fig.add_subplot(r0[3]); d.plot(cur.eta2_min, cur.frac_replicated, "-o", ms=3, color=K["green"]); d.set_ylim(0, 1.02); d.set_xlabel("eta2 minimum", labelpad=2); d.set_ylabel("fraction replicated", color=K["green"]); d.axvline(ETA, ls=":", color=K["grey"])
d2 = d.twinx(); d2.plot(cur.eta2_min, cur.discovery, "-s", ms=3, color=K["orange"]); d2.set_yscale("log"); d2.set_ylabel("discovery loci", color=K["orange"]); d.spines[["top"]].set_visible(False); d2.spines[["top"]].set_visible(False); let(d, "D")
# E volcano
e = fig.add_subplot(r1[0]); tt = T[T.status == "ok"].copy(); tt = tt.merge(fl[["bed_idx", "detected", "confirmed"]], on="bed_idx", how="left"); tt["x"] = tt.sign * np.sqrt(tt.eta2.clip(lower=0)); tt["yv"] = -np.log10(tt.meta_p.clip(lower=1e-30))
oth = tt[~(tt.replicated.fillna(False).astype(bool))]; rep = tt[tt.replicated.fillna(False).astype(bool) & ~tt.detected.fillna(False).astype(bool)]; det = tt[tt.detected.fillna(False).astype(bool) & ~tt.confirmed.fillna(False).astype(bool)]; cf = tt[tt.confirmed.fillna(False).astype(bool)]
for dd, c, lab in [(oth, K["grey"], "not replicated"), (rep, K["green"], "replicated"), (det, K["blue"], "Detected"), (cf, K["verm"], "Confirmed")]: e.scatter(dd.x, dd.yv, s=4, c=c, alpha=0.5, linewidths=0, label=lab, rasterized=True)
e.set_xlabel("signed sqrt(eta2)", labelpad=2); e.set_ylabel("-log10 meta-analysis p", labelpad=2); e.legend(frameon=False, markerscale=3, loc="upper left", fontsize=6); e.spines[["top", "right"]].set_visible(False); let(e, "E")
# F PIPs
f = fig.add_subplot(r1[1]); fm = fl.dropna(subset=["susie_pip_repeat", "lead_snp_pip"]); f.scatter(fm.lead_snp_pip, fm.susie_pip_repeat, s=4, c=np.where(fm.confirmed.astype(bool), K["verm"], K["grey"]), alpha=0.6, linewidths=0, rasterized=True)
f.axhline(0.95, ls=":", color=K["grey"]); f.set_xlabel("lead SNP PIP", labelpad=2); f.set_ylabel("repeat SuSiE PIP", labelpad=2); f.spines[["top", "right"]].set_visible(False); let(f, "F")
# G |r|
g_ = fig.add_subplot(r1[2]); v = fl.lead_snp_r_repeat.abs().dropna(); g_.hist(v, bins=np.linspace(0, 1, 21), color=K["grey"]); g_.set_xlabel("|r| lead SNP vs repeat length", labelpad=2); g_.set_ylabel("fine-mapped loci", labelpad=2); g_.spines[["top", "right"]].set_visible(False); let(g_, "G")
# H detected / confirmed by direction
h = fig.add_subplot(r1[3]); cnt = [[int(((fl.direction == dr) & fl.detected.astype(bool)).sum()) for dr in ("gain", "loss")], [int(((fl.direction == dr) & fl.confirmed.astype(bool)).sum()) for dr in ("gain", "loss")]]
w = 0.38; xs = np.arange(2); h.bar(xs - w / 2, cnt[0], w, color=K["blue"], label="Detected"); h.bar(xs + w / 2, cnt[1], w, color=K["verm"], label="Confirmed"); h.set_xticks(xs); h.set_xticklabels(["length-up", "length-down"]); h.set_ylabel("loci"); h.set_ylim(0, 1.3 * max(max(cnt[0]), max(cnt[1]))); h.legend(frameon=False, loc="upper right"); h.spines[["top", "right"]].set_visible(False); let(h, "H")
# I, J enrichment
def sub(groups, mot=False):
    x = en[en.group.isin(groups)].copy()
    if mot: x = x[x.feature.str.len() > 0]
    return x
ei = en[(en.group.isin(["Genomic element", "CpG island", "TSS"])) | ((en.group == "Motif") & (en.feature == "contains CpG"))].reset_index(drop=True)
lab_i = [(g_ + ": " + f_) if g_ in ("CpG island", "TSS") else (f_ if g_ == "Genomic element" else "motif contains CpG") for g_, f_ in zip(ei.group, ei.feature)]
em = en[en.group.isin(["Motif size"]) | ((en.group == "Motif") & (en.feature != "contains CpG"))].reset_index(drop=True)
lab_m = [("motif " + f_) if g_ == "Motif size" else f_ for g_, f_ in zip(em.group, em.feature)]
for j, (df_, lab, ttl, ltr) in enumerate([(ei, lab_i, "Genomic element", "I"), (em, lab_m, "Repeat motif", "J")]):
    sp = GridSpecFromSubplotSpec(1, 2, subplot_spec=r2[j], width_ratios=[1.3, 1], wspace=0.06); axb = fig.add_subplot(sp[0]); axf = fig.add_subplot(sp[1], sharey=None)
    LP.draw_enrichment(axb, axf, df_, lab, np.array([K["verm"]] * len(df_)))
    axb.set_title(ttl, fontsize=8, loc="left", pad=4); let(axb, ltr)
    if j == 0: axb.legend(frameon=False, fontsize=6, loc="upper right")
fig.text(0.02, 0.012, "Final set = Confirmed loci (SuSiE PIP > 0.95 and FINEMAP PIP > 0.5; replicated; eta2 >= %.2f) vs all other tested loci; Fisher exact, * BH q < 0.05. Example levels with <= 20 persons are not shown. Autosomes." % ETA, fontsize=6)
os.makedirs(OD, exist_ok=True); fig.savefig(OD + "fig2_composed.png", dpi=300); fig.savefig(OD + "fig2_composed.pdf"); print("saved", OD + "fig2_composed.png")
