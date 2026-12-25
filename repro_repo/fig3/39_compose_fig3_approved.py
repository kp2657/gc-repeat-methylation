"""39_compose_fig3_approved.py: composed Fig 3 in the approved (v20) layout. Env: F3_OUT, F23_OUT, F3_UNIV, F23_FIG1_OUT.
A flowchart funnel (gain/loss) | B called-allele statistic scatter | C Venn with Fig 2 Confirmed | D four example loci (allele length vs window methylation: grey common alleles, band p5-p95, dashed threshold, called alleles green; per-CpG track rows added when the track table exists) | E-H element/motif bars + odds ratios. Output F3_OUT/figs/fig3_composed_" + TG + "INTERNAL.png/pdf."""
import os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.patches import Circle
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/../fig23"); sys.path.insert(0, HERE + "/../config")
import lib_panels as LP  # also loads fontguard (Nimbus Sans)
import warnings; warnings.filterwarnings("ignore")
O = os.environ["F3_OUT"]; F = os.environ["F23_OUT"]; F1 = os.environ.get("F23_FIG1_OUT", os.path.expanduser("~/fig1_run/out/fig1/")); K = LP.OKI; PFX = os.environ.get("F3_PFX", "called"); TG = "dyn_" if PFX == "dyn" else ""; GR = "#009E73"
plt.rcParams.update({"font.size": 7, "axes.labelsize": 7.5, "axes.titlesize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "pdf.fonttype": 42})
steps = {d: pd.read_csv(F + "fig_" + PFX + "%s_final/funnel_steps.csv" % d).n.values for d in ("gain", "loss")}
fin = {d: pd.read_csv(F + "fig_" + PFX + "%s_final/final_loci_fm95.csv" % d) for d in ("gain", "loss")}
steps = {d: np.array(list(steps[d][:-1]) + [int(fin[d].confirmed.astype(bool).sum())]) for d in steps}
lt = pd.read_csv(os.environ["F3_UNIV"] + "/locus_table_ml2.tsv", sep="\t").rename(columns={"new_index": "bed_idx"}).merge(pd.read_csv(F1 + "locus_catalog_features.csv")[["LocusId", "GencodeGeneName"]], on="LocusId", how="left").set_index("bed_idx")
MOT = lt.ReferenceMotif.str.len(); en = pd.read_csv(F + "feat_f3_" + TG + "both/enrichment_INTERNAL.csv")
cand = pd.read_csv(O + "/cand_alleles_INTERNAL.csv"); cloud = pd.read_csv(O + "/common_cloud_INTERNAL.csv"); calls = pd.read_csv(O + "/calls.csv").set_index("bed_idx")
f2 = pd.read_csv(F + "fig_sum_final_fm95/final_loci.csv"); c2 = set(f2.loc[f2.confirmed.astype(bool), "bed_idx"].astype(int))
conf = {d: fin[d][fin[d].confirmed.astype(bool)] for d in fin}; cb = {d: set(conf[d].bed_idx.astype(int)) for d in conf}
def m(n): return "<=20" if n <= 20 else "{:,}".format(int(n))
def let(ax, s, dx=-0.02): ax.text(dx, 1.04, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")
fig = plt.figure(figsize=(8.6, 17.0)); gs = GridSpec(3, 1, figure=fig, height_ratios=[1.15, 2.6, 2.9], hspace=0.36, left=0.12, right=0.985, top=0.975, bottom=0.06)
r0 = GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[0], width_ratios=[2.0, 1.05, 1.15], wspace=0.34)
a = fig.add_subplot(r0[0]); GE = "\u2265"
lab = ["outlier loci (Fig 1 rule)", "assessable (enough alleles)", GE + "3 outlier alleles", GE + "3 called alleles", "methylation assoc.", "replicated", "SuSiE PIP > 0.95", "+ lead-SNP conditioning: Confirmed"]
rules = ["Fig 1 rule: longest allele " + GE + "5x p90 or large gap",
         "window and " + GE + "8 common alleles (at or below the locus 90th percentile)",
         "outlier allele = longer than the locus 90th percentile, with methylation data",
         "counts below are gain / loss; each outlier allele tested vs the length-trend baseline: BH q < 0.05, shift " + GE + "0.2" if PFX == "dyn" else "frozen band rule: " + GE + "3 alleles beyond the p5-p95 band by one band width",
         "carrier allele length vs flank-CpG methylation; BH q < 0.05",
         "same sign in all ancestries; meta BH q < 0.05",
         "repeat PIP > 0.95",
         "repeat PIP > 0.95"]
cdy = pd.read_csv(O + "/dyn/calls_dyn.csv"); N_FIT = int(cdy.n_common.notna().sum()); N_OUT = int((cdy.n_cand >= 3).sum())
def sv(d, k):
    v = steps[d]
    if k == 0: return 3733
    if k == 1: return N_FIT
    if k == 2: return N_OUT
    return int(v[[1, 2, 3, len(v) - 2, len(v) - 1][k - 3]])
fl = [(("{:,}".format(sv("gain", k)) if k < 3 else "%s / %s" % ("{:,}".format(sv("gain", k)), "{:,}".format(sv("loss", k)))), lab[k], rules[k]) for k in range(8)]
LP.draw_flow(a, fl, fs=5.5); let(a, "A", 0.0)
tl = {d: pd.read_csv(F + "fig2_" + PFX + "%s/locus_table.csv" % d) for d in ("gain", "loss")}; GN, LS = "#009E73", "#CC79A7"
b = fig.add_subplot(r0[1])
cdyn = pd.read_csv(os.environ["F3_OUT"] + "/dyn/calls_dyn.csv").set_index("bed_idx")
rng = np.random.RandomState(1)
for d, mk, col in (("gain", "o", GN), ("loss", "s", LS)):
    t = tl[d].copy(); nf = cdyn["dyn_n_" + d].reindex(t.bed_idx.astype(int).values).fillna(0).values
    x = np.log10(1 + nf) + rng.uniform(-0.04, 0.04, len(t)); ok = (t.status == "ok").values
    y = np.where(ok, np.log10(1 + np.abs(t.stat.fillna(0).values)), -0.25 + rng.uniform(-0.08, 0.08, len(t)))
    isc = np.isin(t.bed_idx.astype(int).values, list(cb[d]))
    b.scatter(x[~ok], y[~ok], s=2, c="#DDDDDD", marker=mk, lw=0, rasterized=True, label=("no statistic (<3 called alleles)" if d == "gain" else None))
    b.scatter(x[ok & ~isc], y[ok & ~isc], s=3, c="#999999", marker=mk, lw=0, rasterized=True, label=("tested (>=3 called alleles)" if d == "gain" else None))
    b.scatter(x[isc], y[isc], s=5, c=col, marker=mk, lw=0, rasterized=True, label="Confirmed " + d)
b.set_xticks(np.log10(1 + np.array([0, 1, 2, 5, 20, 100]))); b.set_xticklabels(["0", "1", "2", "5", "20", "100"])
b.set_xlabel("called alleles per locus (all 3,733 outlier loci)"); b.set_ylabel("log10(1 + |statistic|)"); b.legend(frameon=False, fontsize=6, loc="lower right"); b.set_yticks([-0.25, 0, 0.5, 1.0, 1.5, 2.0]); b.set_yticklabels(["none", "0", "0.5", "1.0", "1.5", "2.0"]); b.spines[["top", "right"]].set_visible(False); let(b, "B")
c = fig.add_subplot(r0[2]); n3c = len(cb["gain"]) + len(cb["loss"]); both = len(c2 & (cb["gain"] | cb["loss"])); n2 = len(c2); r1, r2 = np.sqrt(n3c), np.sqrt(n2); s = 1.0
c.add_patch(Circle((-r2 * 0.0, 0), r2, fc="#0072B2", alpha=0.35, ec="k", lw=0.6)); c.add_patch(Circle((r2 + r1 * 0.55 - r1 * 0.0, 0), r1, fc=GR, alpha=0.45, ec="k", lw=0.6))
c.set_xlim(-r2 * 1.1, r2 + r1 * 0.55 + r1 * 1.1); c.set_ylim(-r2 * 1.2, r2 * 1.35); c.set_aspect("equal"); c.axis("off")
c.text(0, 0, "{:,}".format(n2 - both), ha="center", fontsize=7); c.text(r2 + r1 * 0.55, 0, "{:,}".format(n3c - both), ha="center", fontsize=7); c.text(r2 * 0.9, -r2 * 1.12, "shared: %d" % both, ha="center", fontsize=6.5)
c.text(0, r2 * 1.1, "Fig 2 Confirmed\n(length-methylation)", ha="center", fontsize=6.5); c.text(r2 + r1 * 0.55, r2 * 0.75, "Fig 3 Confirmed\n(called alleles)", ha="center", fontsize=6.5); let(c, "C", 0.0)
ex = [(15357, None, "gain"), (85918, "LINGO3", "gain"), (12226, "AFF3", "gain"), (255, None, "gain")]
for d in ("gain", "loss"):
    q = conf[d][~conf[d].bed_idx.astype(int).isin([e[0] for e in ex])]
    q = q.assign(nc=calls.reindex(q.bed_idx.astype(int))["n_" + d].values).sort_values("nc", ascending=False)
    for _, r in q.iterrows():
        cc = cand[(cand.bed_idx == r.bed_idx) & (cand[d] == 1)]
        if cc.len_bp.round().nunique() >= 5 and len(cc) > 20: ex.append((int(r.bed_idx), None, d)); break
ex = ex[:4]
TR = pd.read_csv(O + "/tracks_INTERNAL.csv"); TL = pd.read_csv(O + "/tracks_loci.csv").set_index("bed_idx")
def stitch(v):
    v = np.array(v, float); m_ = np.isfinite(v)
    if 0 < m_.sum() < len(v): v[~m_] = np.interp(np.where(~m_)[0], np.where(m_)[0], v[m_])
    return v
def fillg(M):
    M = np.array(M, float)
    for r_ in range(M.shape[0]):
        v = M[r_]; m_ = np.isfinite(v)
        if 0 < m_.sum() < len(v): v[~m_] = np.interp(np.where(~m_)[0], np.where(m_)[0], v[m_])
        elif m_.sum() == 0: v[:] = 0
    return M
rng = np.random.default_rng(1); r1g = GridSpecFromSubplotSpec(4, 4, subplot_spec=gs[1], wspace=0.3, hspace=0.45, height_ratios=[1.1, 1.7, 0.7, 1.5])
for j, (bi, nm, d) in enumerate(ex):
    col = GN if d == "gain" else LS; mot = MOT.loc[bi]; cl = cloud[cloud.bed_idx == bi]; cd = cand[cand.bed_idx == bi]; cl_c = cd[cd[d] == 1]; ot = cd[cd[d] != 1]
    name = nm or ("%s:%s" % (TL.loc[bi, "chrom"], "{:,}".format(int(TL.loc[bi, "start"]))))
    t = TR[TR.bed_idx == bi].copy(); t["f"] = t.nmod / t["cov"].clip(lower=1); pos = np.sort(t.pos.unique()); t["k"] = t.pos.map({p_: k_ for k_, p_ in enumerate(pos)}); nC = len(pos)
    wk = sorted(t[t.in_win].k.unique()); rep = int(np.searchsorted(pos, TL.loc[bi, "start"]))
    def mat(g_):
        g = t[t.group == g_]; return g.assign(a=g.person.astype(str) + "_" + g.hp.astype(str)).pivot_table(index="a", columns="k", values="f").reindex(columns=range(nC)).values
    Mr = mat("common"); Mt = mat("called")
    Mr = Mr[np.isfinite(Mr).mean(1) >= 0.3]; Mt_ = Mt[np.isfinite(Mt).mean(1) >= 0.3]
    if len(Mt_) < 2: Mt_ = Mt[np.isfinite(Mt).mean(1) >= 0.1]
    Mt = Mt_; ri = rng.choice(len(Mr), min(24, len(Mr)), replace=False); ti = rng.choice(len(Mt), min(9, len(Mt)), replace=False)
    a0 = fig.add_subplot(r1g[0, j]); xx = np.arange(nC)
    a0.fill_between(xx, stitch(np.nanpercentile(Mr, 25, 0)), stitch(np.nanpercentile(Mr, 75, 0)), color="k", alpha=.12, lw=0); a0.plot(xx, stitch(np.nanmean(Mr, 0)), color="k", lw=.7); a0.plot(xx, stitch(np.nanmean(Mt, 0)), color=col, lw=.9)
    if wk: a0.axvspan(min(wk), max(wk), color=col, alpha=.2, lw=0)
    a0.axvline(rep, color="k", ls=":", lw=.6); a0.set_ylim(0, 1); a0.set_xticks([]); a0.set_title("%s %s" % (name, d), pad=2, fontsize=7)
    if j == 0: a0.set_ylabel("mean methylation"); let(a0, "D", -0.3)
    for nmr, Mm, ids, gi in (("reference\nalleles", Mr, ri, 1), ("outlier\nalleles", Mt, ti, 2)):
        h = fig.add_subplot(r1g[gi, j]); h.imshow(fillg(Mm[ids]), aspect="auto", cmap="YlOrBr", vmin=0, vmax=1, interpolation="nearest"); h.set_xticks([]); h.set_yticks([]); h.axvline(rep - .5, color="k", ls=":", lw=.6)
        if gi == 1:
            runs_ = np.split(np.array(wk), np.where(np.diff(wk) > 1)[0] + 1) if len(wk) else []
            for r_ in runs_: h.plot([r_[0] - .5, r_[-1] + .5], [-1.6, -1.6], color=col, lw=3, solid_capstyle="butt", clip_on=False)
            if j == 0: h.text(-0.04, -1.6, "calling window", transform=h.get_yaxis_transform(), ha="right", va="center", fontsize=6, color=col, clip_on=False)
        for s_ in h.spines.values(): s_.set_visible(False)
        if j == 0: h.set_ylabel(nmr, labelpad=1, fontsize=7)
    h.set_xlabel("%d CpGs plotted; %d in window" % (nC, len(wk)), labelpad=1, fontsize=6.5)
    s_ = fig.add_subplot(r1g[3, j]); p5, p95, w = calls.loc[bi, ["p5", "p95", "w"]]; th = p95 + w if d == "gain" else p5 - w
    if len(cl) > 3000: cl = cl.sample(3000, random_state=1)
    s_.scatter(cl.len_bp / mot, cl.m, s=2, c="#999999", alpha=.25, lw=0, rasterized=True); s_.scatter(ot.len_bp / mot, ot.m, s=2, c="#999999", alpha=.25, lw=0, rasterized=True); s_.scatter(cl_c.len_bp / mot, cl_c.m, s=11, c=col, alpha=1, lw=.4, edgecolors="k")
    s_.axhspan(p5, p95, color="#bbbbbb", alpha=.25, lw=0); s_.axhline(th, color="k", lw=.5, ls="--"); s_.set_xscale("log"); s_.xaxis.set_minor_formatter(NullFormatter()); s_.set_ylim(-0.03, 1.03)
    s_.set_xlabel("allele length (repeat units)"); s_.spines[["top", "right"]].set_visible(False)
    if j == 0: s_.set_ylabel("region methylation")
rr = GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[2], hspace=0.28)
for ri, (dd, letters) in enumerate((("gain", "EFGHIJ"), ("loss", "KLMNOP"))):
    en = pd.read_csv(F + "feat_f3_" + TG + "%s/enrichment_INTERNAL.csv" % dd)
    r2g = GridSpecFromSubplotSpec(1, 3, subplot_spec=rr[ri], wspace=0.34)
    ei = en[(en.group.isin(["Genomic element", "CpG island", "TSS"])) | ((en.group == "Motif") & (en.feature == "contains CpG"))].reset_index(drop=True)
    lab_i = [(("CGI " if g_ == "CpG island" else "TSS ") + f_.replace("intersecting", "overlap").replace("within 1 kb", "<1 kb")) if g_ in ("CpG island", "TSS") else (f_ if g_ == "Genomic element" else "motif has CpG") for g_, f_ in zip(ei.group, ei.feature)]
    el = en[en.group == "Motif size"].reset_index(drop=True); lab_l = [f_ + " bp" if str(f_).isdigit() else str(f_) for f_ in el.feature]
    em = en[(en.group == "Motif") & (en.feature != "contains CpG")].reset_index(drop=True); lab_m = list(em.feature)
    cc_ = GN if dd == "gain" else LS
    for j, (df_, lb, ttl) in enumerate([(ei, lab_i, "Genomic element, %s" % dd), (el, lab_l, "Repeat motif length, %s" % dd), (em, lab_m, "Repeat motif, %s" % dd)]):
        sp = GridSpecFromSubplotSpec(1, 2, subplot_spec=r2g[j], width_ratios=[1.1, 1], wspace=0.1); axb = fig.add_subplot(sp[0]); axf = fig.add_subplot(sp[1])
        LP.draw_enrichment(axb, axf, df_, lb, np.array([cc_] * len(df_)), fs=6.5); axb.set_title(ttl, fontsize=7, loc="left", pad=4); let(axb, letters[2 * j], -0.02); let(axf, letters[2 * j + 1], -0.05)
fig.text(0.12, 0.012, "Confirmed = replicated, SuSiE PIP > 0.95 and lead-SNP conditioning (BH q < 0.05, at least 25% of the marginal effect retained). Background for enrichment: all outlier loci with a window. Counts <= 20 shown as <=20. Autosomes.", fontsize=5.5)
os.makedirs(O + "/figs", exist_ok=True); fig.text(0.5, 0.9995, ("Per-locus call rule (examples in D show the frozen p5/p95 band)" if PFX == "dyn" else "Frozen p5/p95 band call rule"), ha="center", va="top", fontsize=7, color="#555555")
os.makedirs(O + "/figs", exist_ok=True); fig.savefig(O + "/figs/fig3_composed_" + TG + "INTERNAL.png", dpi=300); fig.savefig(O + "/figs/fig3_composed_" + TG + "INTERNAL.pdf"); print("saved", ex)
