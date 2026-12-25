"""lib_gainloss.py: gain-vs-loss feature enrichment summary (one dot per feature).
x = log2 odds ratio of the feature in gain loci vs loss loci (right: enriched in gain, left: enriched in loss); y = -log10 Fisher p."""
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
CLS = {"Genomic element": "#0072B2", "Repeat length": "#E69F00", "Repeat motif": "#9467BD"}
def table(gain_csv, loss_csv):
    g = pd.read_csv(gain_csv); l = pd.read_csv(loss_csv)
    ng = float((g.n_fg / (g.pct_fg / 100.0)).replace([np.inf, -np.inf], np.nan).dropna().median()); nl = float((l.n_fg / (l.pct_fg / 100.0)).replace([np.inf, -np.inf], np.nan).dropna().median())
    m = g.merge(l, on=["group", "feature"], suffixes=("_g", "_l"))
    rows = []
    for _, r in m.iterrows():
        a = int(r.n_fg_g); b = int(r.n_fg_l); c = int(round(ng - a)); d = int(round(nl - b))
        if a + b < 1: continue
        o, p = fisher_exact([[a, b], [c, d]])
        o = ((a + .5) * (d + .5)) / ((b + .5) * (c + .5))
        grp = r.group; f = str(r.feature)
        if grp in ("Genomic element", "CpG island", "TSS"):
            cl = "Genomic element"; lab = ((("CGI " if grp == "CpG island" else "TSS ") + f.replace("intersecting", "overlap").replace("within 1 kb", "<1 kb")) if grp in ("CpG island", "TSS") else f)
        elif grp == "Motif size":
            cl = "Repeat length"; lab = f + " bp" if f.isdigit() else f
        else:
            cl = "Repeat motif"; lab = "motif has A/T" if "A/T" in f else ("motif has CpG" if "CpG" in f else f)
        rows.append(dict(cls=cl, label=lab, a=a, b=b, pct_gain=100.0 * a / ng, pct_loss=100.0 * b / nl, log2or=np.log2(o), p=p))
    t = pd.DataFrame(rows)
    if len(t):
        from statsmodels.stats.multitest import multipletests
        t["q"] = multipletests(t.p, method="fdr_bh")[1]
    return t, ng, nl
def draw(ax, gain_csv, loss_csv, nlab=14, classes=None):
    t, ng, nl = table(gain_csv, loss_csv)
    if classes: t = t[t.cls.isin(classes)].reset_index(drop=True)
    t["y"] = -np.log10(t.p.clip(lower=1e-300))
    for cl, col in CLS.items():
        s = t[t.cls == cl]
        if len(s) == 0: continue
        ax.scatter(s.log2or, s.y, s=18 + 2.0 * np.sqrt(s.a + s.b), c=col, edgecolor=np.where(s.q < 0.05, "k", "none"), linewidth=0.6, alpha=0.9, label=cl, zorder=3)
    ax.axvline(0, c="#888888", lw=0.6, zorder=1); ax.axhline(-np.log10(0.05), c="#BBBBBB", lw=0.5, ls="--", zorder=1)
    ax.set_ylim(-0.4, float(t.y.max()) * 1.18)
    top = t.sort_values("p").head(nlab)
    used = []
    for _, r in top.iterrows():
        dx = 0.06 if r.log2or >= 0 else -0.06
        ax.annotate(r.label, (r.log2or, r.y), xytext=(r.log2or + dx, r.y + 0.12), fontsize=5.5, ha="left" if r.log2or >= 0 else "right", va="bottom", zorder=4)
    lim = max(0.5, float(np.nanmax(np.abs(t.log2or))) * 1.25); ax.set_xlim(-lim, lim)
    ax.set_xlabel("log2 odds ratio, gain vs loss loci", labelpad=2); ax.set_ylabel("-log10 p (Fisher, gain vs loss)", labelpad=2)
    ax.text(-lim * 0.98, ax.get_ylim()[1] * 0.97, "enriched in loss", ha="left", va="top", fontsize=6.5, color="#CC79A7", fontweight="bold")
    ax.text(lim * 0.98, ax.get_ylim()[1] * 0.97, "enriched in gain", ha="right", va="top", fontsize=6.5, color="#009E73", fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    if not classes: ax.legend(frameon=False, fontsize=6, loc="lower center", ncol=3, bbox_to_anchor=(0.5, 1.0), handletextpad=0.2, columnspacing=1.0)
    ax.set_title("n = %d gain, %d loss loci; black outline: BH q < 0.05" % (round(ng), round(nl)), fontsize=6, loc="left", pad=14)
    return t


def bars(fig, spec, csv, dd, title, letters, fs=6.5):
    import numpy as np, pandas as pd, lib_panels as LP
    from matplotlib.gridspec import GridSpecFromSubplotSpec
    en = pd.read_csv(csv)
    cc = "#009E73" if dd == "gain" else "#CC79A7"
    r2g = GridSpecFromSubplotSpec(1, 3, subplot_spec=spec, width_ratios=[1.1, 1, 1.15], wspace=0.34)
    ei = en[(en.group.isin(["Genomic element", "CpG island", "TSS"])) | ((en.group == "Motif") & (en.feature.isin(["contains CpG", "contains A/T"])))].reset_index(drop=True)
    lab_i = [(("CGI " if g_ == "CpG island" else "TSS ") + f_.replace("intersecting", "overlap").replace("within 1 kb", "<1 kb")) if g_ in ("CpG island", "TSS") else (f_ if g_ == "Genomic element" else ("motif has A/T" if "A/T" in f_ else "motif has CpG")) for g_, f_ in zip(ei.group, ei.feature)]
    el = en[en.group == "Motif size"].reset_index(drop=True); lab_l = [f_ + " bp" if str(f_).isdigit() else str(f_) for f_ in el.feature]
    em = en[(en.group == "Motif") & (~en.feature.isin(["contains CpG", "contains A/T"]))].reset_index(drop=True); lab_m = list(em.feature)
    for j, (df_, lb, ttl) in enumerate([(ei, lab_i, title), (el, lab_l, "Repeat motif length"), (em, lab_m, "Repeat motif")]):
        sp = GridSpecFromSubplotSpec(1, 2, subplot_spec=r2g[j], width_ratios=[1.1, 1], wspace=0.1)
        axb = fig.add_subplot(sp[0]); axf = fig.add_subplot(sp[1])
        LP.draw_enrichment(axb, axf, df_, lb, np.array([cc] * len(df_)), fs=fs)
        axb.set_title(ttl, fontsize=7, loc="left", pad=4)
        axb.text(-0.03, 1.04, letters[2*j], transform=axb.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")
        axf.text(-0.05, 1.04, letters[2*j+1], transform=axf.transAxes, fontsize=10, fontweight="bold", va="bottom")


def draw2(fig, spec, gain_csv, loss_csv, letters, nlab=10):
    from matplotlib.gridspec import GridSpecFromSubplotSpec
    sp = GridSpecFromSubplotSpec(1, 2, subplot_spec=spec, wspace=0.28)
    for j, (cl, ttl) in enumerate([("Genomic element", "Genomic element"), ("Repeat motif", "Repeat motif")]):
        ax = fig.add_subplot(sp[j]); draw(ax, gain_csv, loss_csv, nlab=nlab, classes=[cl]); ax.set_title(ttl, fontsize=7, loc="left", pad=14)
        ax.text(-0.03, 1.04, letters[j], transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")
