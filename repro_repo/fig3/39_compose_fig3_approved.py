"""39_compose_fig3_approved.py: composed Fig 3 in the approved (v20) layout. Env: F3_OUT, F23_OUT, F3_UNIV, F23_FIG1_OUT.
A flowchart funnel (gain/loss) | B called-allele statistic scatter | C Venn with Fig 2 Confirmed | D four example loci (allele length vs window methylation: grey common alleles, band p5-p95, dashed threshold, called alleles green; per-CpG track rows added when the track table exists) | E-H element/motif bars + odds ratios. Output F3_OUT/figs/fig3_composed_INTERNAL.png/pdf."""
import os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.patches import Circle
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/../fig23"); sys.path.insert(0, HERE + "/../config")
import lib_panels as LP
O = os.environ["F3_OUT"]; F = os.environ["F23_OUT"]; F1 = os.environ.get("F23_FIG1_OUT", os.path.expanduser("~/fig1_run/out/fig1/")); K = LP.OKI; GR = "#009E73"
plt.rcParams.update({"font.size": 7, "axes.labelsize": 7.5, "axes.titlesize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
steps = {d: pd.read_csv(F + "fig_called%s_final/funnel_steps.csv" % d).n.values for d in ("gain", "loss")}
fin = {d: pd.read_csv(F + "fig_called%s_final/final_loci.csv" % d) for d in ("gain", "loss")}
lt = pd.read_csv(os.environ["F3_UNIV"] + "/locus_table_ml2.tsv", sep="\t").rename(columns={"new_index": "bed_idx"}).merge(pd.read_csv(F1 + "locus_catalog_features.csv")[["LocusId", "GencodeGeneName"]], on="LocusId", how="left").set_index("bed_idx")
MOT = lt.ReferenceMotif.str.len(); en = pd.read_csv(F + "feat_f3_both/enrichment_INTERNAL.csv")
cand = pd.read_csv(O + "/cand_alleles_INTERNAL.csv"); cloud = pd.read_csv(O + "/common_cloud_INTERNAL.csv"); calls = pd.read_csv(O + "/calls.csv").set_index("bed_idx")
f2 = pd.read_csv(F + "fig_sum_final/final_loci.csv"); c2 = set(f2.loc[f2.confirmed.astype(bool), "bed_idx"].astype(int))
conf = {d: fin[d][fin[d].confirmed.astype(bool)] for d in fin}; cb = {d: set(conf[d].bed_idx.astype(int)) for d in conf}
def m(n): return "<=20" if n <= 20 else "{:,}".format(int(n))
def let(ax, s, dx=-0.02): ax.text(dx, 1.04, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")
fig = plt.figure(figsize=(8.6, 14.2)); gs = GridSpec(3, 1, figure=fig, height_ratios=[1.15, 2.6, 1.3], hspace=0.36, left=0.12, right=0.985, top=0.975, bottom=0.06)
r0 = GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[0], width_ratios=[1.35, 1, 1], wspace=0.35)
a = fig.add_subplot(r0[0]); lab = ["autosomal outlier loci", "called (>= 3 alleles, testable)", "discovery BH q<0.05", "replicated", "Detected", "Confirmed"]
rules = ["", "frozen band rule on de novo window (>= 3 CpGs, gaps > 200 bp break); >= 3 alleles beyond p5-p95 band by one band width", "scan BH q < 0.05 (per direction)", "same sign in every testable ancestry; meta BH q < 0.05", "SuSiE repeat PIP > 0.95", "FINEMAP repeat PIP > 0.5 as well"]
fl = []
def sv(d, k): v = steps[d]; return 3733 if k == 0 else int(v[[0, 1, 2, 3, len(v) - 2, len(v) - 1][k]])
for k in range(6): fl.append(("%s / %s" % ("{:,}".format(sv("gain", k)), "{:,}".format(sv("loss", k))), lab[k] + " (gain / loss)", rules[k]))
LP.draw_flow(a, fl, fs=5.5); let(a, "A", 0.0)
b = fig.add_subplot(r0[1])
for d, mk in (("gain", "o"), ("loss", "s")):
    t = fin[d]; x = np.log2(1 + calls.reindex(t.bed_idx.astype(int))["n_" + d].values); y = np.log10(1 + t.stat.values); cf = t.confirmed.astype(bool).values
    b.scatter(x[~cf], y[~cf], s=7, marker=mk, c="#BBBBBB", lw=0); b.scatter(x[cf], y[cf], s=9, marker=mk, c=GR, lw=0, label="Confirmed " + d)
b.set_xlabel("log2(1 + called alleles)"); b.set_ylabel("log10(1 + scan statistic)"); b.legend(frameon=False, fontsize=6); b.spines[["top", "right"]].set_visible(False); let(b, "B")
c = fig.add_subplot(r0[2]); n3c = len(cb["gain"]) + len(cb["loss"]); both = len(c2 & (cb["gain"] | cb["loss"])); n2 = len(c2); r1, r2 = np.sqrt(n3c), np.sqrt(n2); s = 1.0
c.add_patch(Circle((-r2 * 0.0, 0), r2, fc="#0072B2", alpha=0.35, ec="k", lw=0.6)); c.add_patch(Circle((r2 + r1 * 0.55 - r1 * 0.0, 0), r1, fc=GR, alpha=0.45, ec="k", lw=0.6))
c.set_xlim(-r2 * 1.1, r2 + r1 * 0.55 + r1 * 1.1); c.set_ylim(-r2 * 1.2, r2 * 1.35); c.set_aspect("equal"); c.axis("off")
c.text(0, 0, "{:,}".format(n2 - both), ha="center", fontsize=7); c.text(r2 + r1 * 0.55, 0, "{:,}".format(n3c - both), ha="center", fontsize=7); c.text((r2 + r1 * 0.55 - r1) / 2 + r2 / 2 * 0.0 + (r2 - r1 * 0.45) / 2 + r1 * 0.0, -r1 * 1.3, "shared: %d" % both, ha="center", fontsize=6.5)
c.text(0, r2 * 1.1, "Fig 2 Confirmed\n(length-methylation)", ha="center", fontsize=6.5); c.text(r2 + r1 * 0.55, r2 * 0.75, "Fig 3 Confirmed\n(called alleles)", ha="center", fontsize=6.5); let(c, "C", 0.0)
ex = [(12226, "AFF3", "gain"), (85918, "LINGO3", "gain")]
for d in ("gain", "loss"):
    q = conf[d][~conf[d].bed_idx.astype(int).isin([e[0] for e in ex])]
    q = q.assign(nc=calls.reindex(q.bed_idx.astype(int))["n_" + d].values).sort_values("nc", ascending=False)
    for _, r in q.iterrows():
        cc = cand[(cand.bed_idx == r.bed_idx) & (cand[d] == 1)]
        if cc.len_bp.round().nunique() >= 5 and len(cc) > 20: ex.append((int(r.bed_idx), None, d)); break
ex = ex[:2] + [e for e in ex[2:] if e[2] == "gain"][:1] + [e for e in ex[2:] if e[2] == "loss"][:1]
TR = pd.read_csv(O + "/tracks_INTERNAL.csv"); TL = pd.read_csv(O + "/tracks_loci.csv").set_index("bed_idx")
r1g = GridSpecFromSubplotSpec(4, 4, subplot_spec=gs[1], wspace=0.4, hspace=0.35, height_ratios=[1, 0.8, 0.8, 1.5])
for j, (bi, nm, d) in enumerate(ex):
    mot = MOT.loc[bi]; cl = cloud[cloud.bed_idx == bi]; cd = cand[cand.bed_idx == bi]; cl_c = cd[cd[d] == 1]; ot = cd[cd[d] != 1]
    nmx = nm or (lt.loc[bi, "GencodeGeneName"] if isinstance(lt.loc[bi, "GencodeGeneName"], str) else "intergenic")
    t = TR[TR.bed_idx == bi].copy(); t["f"] = t.nmod / t["cov"].clip(lower=1); pos = np.sort(t.pos.unique()); pi = {p_: k for k, p_ in enumerate(pos)}; t["k"] = t.pos.map(pi)
    wk = sorted(t[t.in_win].k.unique()); ax0 = fig.add_subplot(r1g[0, j]); ax1 = fig.add_subplot(r1g[1, j], sharex=ax0); ax2 = fig.add_subplot(r1g[2, j], sharex=ax0)
    ax0.set_title("%s %s (%s)\n%s called %s alleles" % (nmx, lt.loc[bi, "ReferenceMotif"], d, m(len(cl_c)), d), fontsize=6.5, pad=3)
    for grp, col, axh in (("common", "black", ax1), ("called", GR, ax2)):
        g = t[t.group == grp]; mu = g.groupby("k").f.mean(); ax0.plot(mu.index, mu.values, c=col, lw=0.8, label=grp)
        pv = g.assign(a=g.person.astype(str) + "_" + g.hp.astype(str)).pivot_table(index="a", columns="k", values="f"); pv = pv.reindex(columns=range(len(pos)))
        pv = pv.loc[pv.mean(axis=1).sort_values().index] if len(pv) else pv
        axh.imshow(pv.values, aspect="auto", cmap="viridis", vmin=0, vmax=1, interpolation="nearest"); axh.set_yticks([]); axh.set_ylabel(("rest" if grp == "common" else "called") + "\nalleles", fontsize=6)
    if wk: ax0.axvspan(min(wk) - 0.5, max(wk) + 0.5, color="#E69F00", alpha=0.2, lw=0)
    ax0.set_ylim(0, 1); ax0.set_xticks([]); ax0.spines[["top", "right"]].set_visible(False); ax1.set_xticks([]); ax2.tick_params(labelbottom=False)
    ax2.set_xlabel("%d CpGs plotted; %d in window" % (len(pos), len(wk)), fontsize=6, labelpad=2)
    if j == 0: ax0.set_ylabel("mean methylation", fontsize=6.5); ax0.legend(frameon=False, fontsize=5.5, loc="upper left"); let(ax0, "D", -0.3)
    ax = fig.add_subplot(r1g[3, j])
    if len(cl) > 2000: cl = cl.sample(2000, random_state=1)
    ax.scatter(cl.len_bp / mot, cl.m, s=2, c="#BBBBBB", lw=0, rasterized=True); ax.scatter(ot.len_bp / mot, ot.m, s=3, c="#777777", lw=0, rasterized=True); ax.scatter(cl_c.len_bp / mot, cl_c.m, s=5, c=GR, lw=0, rasterized=True)
    p5, p95, w = calls.loc[bi, ["p5", "p95", "w"]]; ax.axhspan(p5, p95, color="#E69F00", alpha=0.18, lw=0); ax.axhline(p95 + w if d == "gain" else p5 - w, ls="--", c="k", lw=0.6)
    ax.set_xlabel("allele length (repeat units)"); ax.set_ylabel("region methylation" if j == 0 else ""); ax.spines[["top", "right"]].set_visible(False)
r2g = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[2], wspace=0.22)
ei = en[(en.group.isin(["Genomic element", "CpG island", "TSS"])) | ((en.group == "Motif") & (en.feature == "contains CpG"))].reset_index(drop=True)
lab_i = [(("CGI " if g_ == "CpG island" else "TSS ") + f_.replace("intersecting", "overlap").replace("within 1 kb", "<1 kb")) if g_ in ("CpG island", "TSS") else (f_ if g_ == "Genomic element" else "motif has CpG") for g_, f_ in zip(ei.group, ei.feature)]
em = en[en.group.isin(["Motif size"]) | ((en.group == "Motif") & (en.feature != "contains CpG"))].reset_index(drop=True); lab_m = [("motif " + f_) if g_ == "Motif size" else f_ for g_, f_ in zip(em.group, em.feature)]
for j, (df_, lb, ttl, l1, l2) in enumerate([(ei, lab_i, "Genomic element", "E", "F"), (em, lab_m, "Repeat motif", "G", "H")]):
    sp = GridSpecFromSubplotSpec(1, 2, subplot_spec=r2g[j], width_ratios=[1.2, 1], wspace=0.08); axb = fig.add_subplot(sp[0]); axf = fig.add_subplot(sp[1])
    LP.draw_enrichment(axb, axf, df_, lb, np.array([K["blue"]] * len(df_)), fs=6.5); axb.set_title(ttl, fontsize=7, loc="left", pad=4); let(axb, l1, -0.02); let(axf, l2, -0.05)
fig.text(0.12, 0.012, "Confirmed = replicated, SuSiE PIP > 0.95 and FINEMAP PIP > 0.5. Background for enrichment: all outlier loci with a window. Counts <= 20 shown as <=20. Autosomes.", fontsize=5.5)
os.makedirs(O + "/figs", exist_ok=True); fig.savefig(O + "/figs/fig3_composed_INTERNAL.png", dpi=300); fig.savefig(O + "/figs/fig3_composed_INTERNAL.pdf"); print("saved", ex)
