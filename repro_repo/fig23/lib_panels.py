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
    axf.axvline(1, color="#444444", lw=0.6, ls="--"); axf.set_xscale("log"); axf.set_yticks(y)
    for yy, q in zip(y, df.q.values):
        if q < 0.05: axf.text(1.02, yy, "*", transform=axf.get_yaxis_transform(), fontsize=8, va="center")
    axf.set_xlabel("odds ratio (95% CI)", fontsize=8, labelpad=2); axf.tick_params(labelsize=fs, length=2, labelleft=False); axf.spines[["top", "right"]].set_visible(False); axb.set_ylim(-0.7, n - 0.3); axf.set_ylim(-0.7, n - 0.3)
