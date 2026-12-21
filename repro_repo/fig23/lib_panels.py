import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)) + "/../stages")
import fontguard  # Nimbus Sans, same as the approved figures
"""lib_panels.py: shared panel helpers for the composed Fig 2 / Fig 3 (examples, enrichment bars + forest, volcano).
Person-level data are read only inside the Workbench; plotted are level means (levels with <= 20 persons are dropped), locus counts and odds ratios."""
import os, numpy as np, pandas as pd
OKI = dict(blue="#0072B2", orange="#E69F00", green="#009E73", verm="#D55E00", grey="#999999", purple="#CC79A7", sky="#56B4E9")
MINN = 21  # All of Us small-cell rule: levels need > 20 persons
def load_example_data(OUT, expo, bed_idx, w_start, w_end):
    """returns persons-aligned (exposure bp, window methylation) for one locus"""
    mp = pd.read_csv(OUT + "locus_packed_map.csv"); row = int(np.where(mp.bed_idx.values == bed_idx)[0][0]); r = mp.iloc[row]
    z = np.load(OUT + "meth/%s_%s.npz" % (r.packed_set, r.chrom)); l = int(np.where(z["bed_idx"] == bed_idx)[0][0])
    pos = z["pos"][l]; sel = (pos >= w_start) & (pos <= w_end) & (~z["intract"][l].astype(bool)) & (pos >= 0)
    M = z["M"][l][sel].astype(float); wm = np.nanmean(np.where(np.isfinite(M), M, np.nan), axis=0) if M.shape[0] else np.full(M.shape[1], np.nan)
    pers = pd.read_csv(OUT + "persons_analysis.csv").person.values; assert len(pers) == len(wm) and np.array_equal(pers, z["persons"]), "person order"
    L = np.load(OUT + "len_%s.npy" % expo, mmap_mode="r")[row].astype(float)
    return L, wm
def level_means(x, y, minn=MINN):
    ok = np.isfinite(x) & np.isfinite(y) & (x > 0); d = pd.DataFrame(dict(x=x[ok], y=y[ok])); g = d.groupby("x").y.agg(["mean", "std", "count"]).reset_index()
    g = g[g["count"] >= minn]; g["se"] = g["std"] / np.sqrt(g["count"]); return g
def draw_example(ax, x_units, y, title, color, xlabel="total repeat length (units)", ylabel="window methylation", fs=7):
    g = level_means(np.round(x_units), y)
    ax.errorbar(g.x, g["mean"], yerr=1.96 * g.se, fmt="o", ms=3, color=color, ecolor=color, elinewidth=0.8, capsize=0)
    ax.set_xlabel(xlabel, fontsize=8, labelpad=2); ax.set_ylabel(ylabel, fontsize=8, labelpad=2); ax.set_title(title, fontsize=fs, loc="left", pad=3)
    ax.tick_params(labelsize=fs, length=2); ax.spines[["top", "right"]].set_visible(False); return g
def draw_enrichment(axb, axf, df, labels, colors, fs=7):
    """df: rows of enrichment_INTERNAL for one foreground; bars = % of foreground vs background, forest = OR (95% CI), * if BH q<0.05"""
    n = len(df); y = np.arange(n)[::-1]
    axb.barh(y + 0.19, df.pct_bg.values, height=0.36, color=OKI["grey"], label="other tested"); axb.barh(y - 0.19, df.pct_fg.values, height=0.36, color=colors, label="final set")
    axb.set_yticks(y); axb.set_yticklabels(labels, fontsize=fs); axb.set_xlabel("% of loci", fontsize=8, labelpad=2); axb.tick_params(labelsize=fs, length=2); axb.spines[["top", "right"]].set_visible(False)
    axf.errorbar(df.OR.values, y, xerr=[df.OR.values - df.lo.values, df.hi.values - df.OR.values], fmt="none", ecolor="#444444", elinewidth=0.8)
    axf.scatter(df.OR.values, y, s=np.where(df.q.values < 0.05, 22, 10), c=np.where(df.q.values < 0.05, colors, "white"), edgecolor="#444444", zorder=3, linewidth=0.7)
    axf.axvline(1, color="#444444", lw=0.6, ls="--"); axf.set_xscale("log"); axf.set_yticks(y); axf.xaxis.set_major_locator(__import__("matplotlib.ticker", fromlist=["x"]).LogLocator(base=10, numticks=4)); axf.xaxis.set_minor_formatter(__import__("matplotlib.ticker", fromlist=["x"]).NullFormatter()); axf.xaxis.set_major_formatter(__import__("matplotlib.ticker", fromlist=["x"]).FuncFormatter(lambda v, p: ("%g" % v)))
    for yy, q in zip(y, df.q.values):
        if q < 0.05: axf.text(1.02, yy, "*", transform=axf.get_yaxis_transform(), fontsize=8, va="center")
    axf.set_xlabel("odds ratio (95% CI)", fontsize=8, labelpad=2); axf.tick_params(labelsize=fs, length=2, labelleft=False); axf.spines[["top", "right"]].set_visible(False); axb.set_ylim(-0.7, n - 0.3); axf.set_ylim(-0.7, n - 0.3)

def draw_flow(ax, steps, last_color="#CFE3F3", fs=6):
    """flowchart funnel like the locked Fig 2: boxes with count + label, arrows, rule text beside each arrow. steps = [(count, label, rule_text_for_arrow_into_this_box)]"""
    import textwrap
    from matplotlib.patches import FancyBboxPatch
    ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off"); n = len(steps); pitch = 100.0 / n; bh = pitch * 0.55
    for i, (cnt, lab, rule) in enumerate(steps):
        top = 100 - i * pitch - 1; yc = top - bh / 2
        ax.add_patch(FancyBboxPatch((3, top - bh), 34, bh, boxstyle="round,pad=0.2,rounding_size=1.2", fc=last_color if i == n - 1 else "#F2F2F2", ec="#555555", lw=0.7))
        ax.text(20, yc + bh * 0.16, cnt, ha="center", va="center", fontsize=fs + 1.5, fontweight="bold"); ax.text(20, yc - bh * 0.22, lab, ha="center", va="center", fontsize=fs)
        if i > 0:
            ax.annotate("", xy=(20, top + 0.3), xytext=(20, top + pitch - bh - 0.3), arrowprops=dict(arrowstyle="->", lw=0.7, color="#555555"))
            if rule: ax.text(41, top + (pitch - bh) / 2, textwrap.fill(rule, 30), ha="left", va="center", fontsize=fs - 0.8, linespacing=1.15)
