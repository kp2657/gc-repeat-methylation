"""19_compose_supp_screened.py: supplementary figure, enrichment of Fig 2 and Fig 3 gain/loss loci vs the 101,019 screened repeats. Env: F23_OUT."""
import os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, HERE + "/../config")
import lib_panels as LP
import warnings; warnings.filterwarnings("ignore")
OUT = os.environ["F23_OUT"]; GN = "#009E73"; LS = "#CC79A7"
fig = plt.figure(figsize=(8.6, 12.0)); gs = GridSpec(4, 1, figure=fig, hspace=0.36, left=0.12, right=0.985, top=0.975, bottom=0.04)
def let(ax, s, dx=-0.02): ax.text(dx, 1.04, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
sets = (("feat_sumvo_all_gain", "gain", "Fig 2", "ABCDEF"), ("feat_sumvo_all_loss", "loss", "Fig 2", "GHIJKL"), ("feat_f3tw_all_gain", "gain", "Fig 3", "MNOPQR"), ("feat_f3tw_all_loss", "loss", "Fig 3", "STUVWX"))
for ri, (d, dd, fg, letters) in enumerate(sets):
    en = pd.read_csv(OUT + d + "/enrichment_INTERNAL.csv")
    r2g = GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[ri], width_ratios=[1.1, 1, 1.15], wspace=0.34)
    ei = en[(en.group.isin(["Genomic element", "CpG island", "TSS"])) | ((en.group == "Motif") & (en.feature.isin(["contains CpG", "contains A/T"])))].reset_index(drop=True)
    lab_i = [(("CGI " if g_ == "CpG island" else "TSS ") + f_.replace("intersecting", "overlap").replace("within 1 kb", "<1 kb")) if g_ in ("CpG island", "TSS") else (f_ if g_ == "Genomic element" else ("motif has A/T" if "A/T" in f_ else "motif has CpG")) for g_, f_ in zip(ei.group, ei.feature)]
    el = en[en.group == "Motif size"].reset_index(drop=True); lab_l = [f_ + " bp" if str(f_).isdigit() else str(f_) for f_ in el.feature]
    em = en[(en.group == "Motif") & (~en.feature.isin(["contains CpG", "contains A/T"]))].reset_index(drop=True); lab_m = list(em.feature)
    cc_ = GN if dd == "gain" else LS
    for j, (df_, lb, ttl) in enumerate([(ei, lab_i, "%s %s: genomic element, vs 101,019 screened" % (fg, dd)), (el, lab_l, "Repeat motif length"), (em, lab_m, "Repeat motif")]):
        sp = GridSpecFromSubplotSpec(1, 2, subplot_spec=r2g[j], width_ratios=[1.1, 1], wspace=0.1); axb = fig.add_subplot(sp[0]); axf = fig.add_subplot(sp[1])
        LP.draw_enrichment(axb, axf, df_, lb, np.array([cc_] * len(df_)), fs=6.5); axb.set_title(ttl, fontsize=7, loc="left", pad=4); let(axb, letters[2 * j], -0.02); let(axf, letters[2 * j + 1], -0.05)
os.makedirs(OUT + "supp_screened", exist_ok=True)
fig.savefig(OUT + "supp_screened/supp_screened_comparison.png", dpi=300); fig.savefig(OUT + "supp_screened/supp_screened_comparison.pdf"); print("saved")
