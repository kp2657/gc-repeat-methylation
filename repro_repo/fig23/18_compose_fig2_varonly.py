"""18_compose_fig2.py: composed Fig 2 in the approved (locked 564) layout. Env: F23_OUT, F23_ETA (0.05), F23_FIG1_OUT.
A flowchart funnel | B meta-analysis volcano | C per-ancestry volcanoes | D, E two example loci per ancestry (levels with > 20 persons) | F, G genomic-element bars + odds ratios | H, I motif bars + odds ratios.
Slope axes: methylation change per SD of repeat length (exposure SD from len_sum.npy). Examples: largest eta2 among Confirmed (one length-up, one length-down) with >= 5 levels."""
import matplotlib.ticker
import os, sys, json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, HERE + "/../config")
import lib_panels as LP
from config_inputs import W
OUT = os.environ["F23_OUT"]; ETA = float(os.environ.get("F23_ETA", "0.05")); F1 = os.environ.get("F23_FIG1_OUT", os.path.expanduser("~/fig1_run/out/fig1/"))
OD = OUT + "fig_sum_varonly_final/"; EX = OUT + "examples_sum_varonly/"; os.makedirs(EX, exist_ok=True); K = LP.OKI
plt.rcParams.update({"font.size": 7, "axes.labelsize": 7.5, "axes.titlesize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "pdf.fonttype": 42})
ANC = ["afr", "eur", "amr", "eas", "sas"]; ACOL = {"afr": "#0072B2", "eur": "#009E73", "amr": "#CC79A7", "eas": "#56B4E9", "sas": "#555555"}
st = pd.read_csv(OD + "funnel_steps.csv").set_index("step").n; fl = pd.read_csv(OUT + "fig_sum_varonly_final/final_loci.csv"); T = pd.read_csv(OUT + "fig2_sum_varonly/locus_table.csv"); en = pd.read_csv(OUT + "feat_sum_varonly_scored/enrichment_INTERNAL.csv")
lt = pd.read_csv(W + "pilot/universe_ml2_inputs/locus_table_ml2.tsv", sep="\t").rename(columns={"new_index": "bed_idx"}); cat = pd.read_csv(F1 + "locus_catalog_features.csv")
lt = lt.merge(cat[["LocusId", "GencodeGeneName"]], on="LocusId", how="left").set_index("bed_idx")
mp = pd.read_csv(OUT + "locus_packed_map.csv"); rowof = dict(zip(mp.bed_idx.values, range(len(mp)))); Lm = np.load(OUT + "len_sum.npy", mmap_mode="r")
t = T[T.status == "ok"].copy(); rows = np.array([rowof[b] for b in t.bed_idx.astype(int)]); order = np.argsort(rows); sd = np.empty(len(t)); sd[order] = np.nanstd(np.asarray(Lm[rows[order]], dtype=np.float32), axis=1)
t["sd"] = sd; t = t[t.sd > 0].copy(); t["slope"] = t.meta_beta * t.sd; LIM = float(np.nanpercentile(t.slope.abs(), 99.5)); t["rep"] = t.replicated.fillna(False).astype(bool) & t.discovery.fillna(False).astype(bool) & (t.eta2 >= ETA)
conf = fl[fl.confirmed.astype(bool)]
def pick(sign):
    c = conf[conf.sign == sign].sort_values("eta2", ascending=False).head(12)
    for _, r in c.iterrows():
        fn = EX + "%d.csv" % r.bed_idx
        if os.path.exists(fn): g = pd.read_csv(fn)
        else:
            Lx, wm = LP.load_example_data(OUT, "sum", int(r.bed_idx), int(r.w_start), int(r.w_end)); mot = len(str(lt.loc[int(r.bed_idx), "ReferenceMotif"])); g = LP.level_means(np.round(Lx / mot), wm); g.to_csv(fn, index=False)
        if len(g) >= 5: return r
    return r
exs = [conf[conf.bed_idx.astype(int) == 40052].iloc[0], pick(-1.0)]  # chr8:688,271 CCCCG (non-linear, locked example) and chr16 example
pers = pd.read_csv(OUT + "persons_analysis.csv"); anc = pers.anc.astype(str).str.lower().values
fig = plt.figure(figsize=(8.6, 15.0)); gs = GridSpec(6, 1, figure=fig, height_ratios=[1.35, 0.8, 0.8, 1.0, 1.0, 1.5], hspace=0.42, left=0.12, right=0.985, top=0.985, bottom=0.05)
r0 = GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[0], width_ratios=[1.5, 1, 1.15], wspace=0.34)
def let(ax, s, dx=-0.02): ax.text(dx, 1.04, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")
# A flowchart
a = fig.add_subplot(r0[0]); keys = [("universe loci", "variable repeats", "variable repeats in Fig 1 (autosomes)"), ("assessable (window + >=1 testable ancestry)", "assessable", "shared window rule (>= 3 CpGs, gaps > 200 bp break); >= 1 testable ancestry"),
    ("discovery BH q<0.05", "discovery", "length-methylation scan, permutation p, BH q < 0.05"), ("replicated", "replicated", "same sign in every testable ancestry; inverse-variance meta BH q < 0.05"),
    ("eta2 >= %.3f" % ETA, "eta2 >= %.2f" % ETA, "eta-squared >= %.2f (permutation)" % ETA), ("Detected (SuSiE PIP>0.95)", "Detected", "SuSiE repeat PIP > 0.95 (+-250 kb, MAF >= 1%, L = 5)"), ("Confirmed (+FINEMAP PIP>0.5)", "Confirmed", "FINEMAP repeat PIP > 0.5 as well")]
steps = []
for k, lab, rule in keys:
    kk = [x for x in st.index if x.startswith(k.split(" (")[0].split(" >=")[0]) ]
    kk = k if k in st.index else (kk[0] if kk else None); steps.append(("{:,}".format(int(st[kk])) if kk else "NA", lab, rule))
_disc = t.discovery.fillna(False).astype(bool); _d2 = _disc & (t.eta2 >= ETA); _n_test = int(t.meta_beta.notna().sum())
_nconf = int(conf.shape[0]); _nrep = int((_d2 & t.rep).sum())
steps = [("{:,}".format(int(st["autosomal repeats"]) if "autosomal repeats" in st.index else 5467), "variable repeats", "variable in Fig 1, autosomes"),
         ("{:,}".format(_n_test), "testable", "window with >= 3 CpGs; >= 1 testable ancestry"),
         ("{:,}".format(int(_disc.sum())), "discovery", "methylation vs repeat length, permutation BH q < 0.05"),
         ("{:,}".format(int((_disc & t.replicated.fillna(False).astype(bool)).sum())), "replicated", "same direction in every testable ancestry; meta-analysis BH q < 0.05"),
         ("{:,}".format(_nrep), "eta-squared", "eta-squared >= %.2f (permutation)" % ETA),
         ("{:,}".format(_nconf), "Confirmed", "fine-mapped: SuSiE repeat PIP > 0.95 and FINEMAP PIP \u2265 0.95")]
LP.draw_flow(a, steps); let(a, "A", 0.0)
from matplotlib.patches import FancyBboxPatch, Rectangle
a.add_patch(Rectangle((0, 2), 42, 15, fc="white", ec="none", zorder=10))
_ng = int((conf.direction == "gain").sum()); _nl = int((conf.direction == "loss").sum())
for _x0, _col, _lab, _n in [(3, "#CDEBDD", "gain", _ng), (22, "#F4D3E4", "loss", _nl)]:
    a.add_patch(FancyBboxPatch((_x0, 6.5), 15, 9.2, boxstyle="round,pad=0.2,rounding_size=1.2", fc=_col, ec="#555555", lw=0.7, zorder=11))
    a.text(_x0 + 7.5, 12.9, "{:,}".format(_n), ha="center", va="center", fontsize=7.5, fontweight="bold", zorder=12); a.text(_x0 + 7.5, 8.7, _lab, ha="center", va="center", fontsize=5.5, zorder=12)
# B meta volcano
b = fig.add_subplot(r0[1]); gx = t.slope.clip(-LIM, LIM); y = t.meta_z.abs().clip(lower=0.1)
b.scatter(gx[~t.rep], y[~t.rep], s=2, c="#BBBBBB", lw=0, rasterized=True); b.scatter(gx[t.rep], y[t.rep], s=2, c="#E69F00", lw=0, rasterized=True)
b.set_yscale("log"); b.axhline(1.96, ls="--", c="k", lw=0.6); b.set_xlim(-LIM * 1.05, LIM * 1.05); b.set_xlabel("signed slope (methylation per SD of repeat length)", labelpad=2); b.set_ylabel("|z| (meta-analysis)", labelpad=2)
b.set_title("{:,} testable loci; {:,} pass discovery and replication".format(int(t.meta_beta.notna().sum()), int(t.rep.sum())), fontsize=7, pad=4); b.spines[["top", "right"]].set_visible(False); let(b, "B")
# C per-ancestry
cg = GridSpecFromSubplotSpec(2, 3, subplot_spec=r0[2], wspace=0.5, hspace=0.75)
for i, an in enumerate(ANC):
    ax = fig.add_subplot(cg[i // 3, i % 3]); q = t[t["beta_" + an].notna() & (t["se_" + an] > 0)]; z = (q["beta_" + an] / q["se_" + an]).abs().clip(lower=0.1); xs = (q["beta_" + an] * q.sd).clip(-LIM, LIM)
    ax.scatter(xs[~q.rep], z[~q.rep], s=1, c="#BBBBBB", lw=0, rasterized=True); ax.scatter(xs[q.rep], z[q.rep], s=1, c="#E69F00", lw=0, rasterized=True); ax.set_yscale("log"); ax.axhline(1.96, ls="--", c="k", lw=0.5); ax.set_xlim(-LIM * 1.05, LIM * 1.05)
    ax.set_title("%s (%s loci)" % (an.upper(), "{:,}".format(len(q))), fontsize=6.5, pad=2); ax.tick_params(length=2, labelsize=5.5); ax.spines[["top", "right"]].set_visible(False)
    if i % 3 == 0: ax.set_ylabel("|z|", fontsize=6.5, labelpad=1)
    if i // 3 == 1 or i == 2: ax.set_xlabel("signed slope", fontsize=6, labelpad=1)
    if i == 0: let(ax, "C", -0.3)
lg = fig.add_subplot(cg[1, 2]); lg.axis("off"); lg.scatter([], [], c="#E69F00", s=8, label="replicated"); lg.scatter([], [], c="#BBBBBB", s=8, label="other"); lg.legend(frameon=False, loc="center", fontsize=6.5)
# D, E per-ancestry examples
for j, r in enumerate(exs):
    bi = int(r.bed_idx); Lx, wm = LP.load_example_data(OUT, "sum", bi, int(r.w_start), int(r.w_end)); mot = len(str(lt.loc[bi, "ReferenceMotif"])); gene = lt.loc[bi, "GencodeGeneName"]; gene = gene if isinstance(gene, str) else "intergenic"
    sg = GridSpecFromSubplotSpec(1, 5, subplot_spec=gs[1 + j], wspace=0.42); first = None
    for i, an in enumerate(ANC):
        ax = fig.add_subplot(sg[i], sharey=first, sharex=first); first = first or ax; sel = anc == an; n = int(np.isfinite(wm[sel] * Lx[sel]).sum())
        if n > 20:
            g = LP.level_means(np.round(Lx[sel] / mot), wm[sel]); ax.errorbar(g.x, g["mean"], yerr=1.96 * g.se, fmt="o", ms=3, color=ACOL[an], elinewidth=0.8, capsize=0)
        ax.set_title("%s (n = %s)" % (an.upper(), "{:,}".format(n) if n > 20 else "<=20"), fontsize=6.5, pad=2); ax.tick_params(length=2, labelsize=6); ax.spines[["top", "right"]].set_visible(False); ax.set_xlabel("repeat units (total)", fontsize=6.5, labelpad=1)
        if i == 0: ax.set_ylabel("window methylation", fontsize=7, labelpad=1); ax.text(0, 1.28, "%s:%s %s repeat" % (r.chrom, "{:,}".format(int(r.start)), lt.loc[bi, "ReferenceMotif"]), transform=ax.transAxes, fontsize=7, fontweight="bold"); let(ax, "DE"[j], -0.35)
import lib_gainloss as GL
GL.bars(fig, gs[3], OUT + "feat_sumvo_scored_gain/enrichment_INTERNAL.csv", "gain", "gain: genomic element, vs variable repeats", "FGHIJK")
GL.bars(fig, gs[4], OUT + "feat_sumvo_scored_loss/enrichment_INTERNAL.csv", "loss", "loss: genomic element, vs variable repeats", "LMNOPQ")
GL.draw2(fig, gs[5], OUT + "feat_sumvo_scored_gain/enrichment_INTERNAL.csv", OUT + "feat_sumvo_scored_loss/enrichment_INTERNAL.csv", "RS")
fig.savefig(OD + "fig2_composed.png", dpi=300); fig.savefig(OD + "fig2_composed.pdf"); print("saved", [int(e.bed_idx) for e in exs])
