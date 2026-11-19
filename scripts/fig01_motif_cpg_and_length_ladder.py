"""Figure 1: how GC-rich repeat motifs differ in CpG content, and what lengths are reported to methylate.

Inputs: none (motif classes are computed; panel B values are literature and internal summaries
recorded in docs/prior_art.md). Aggregate only: no person-level data.
Outputs: outputs/figures/fig01_motif_cpg_and_length_ladder.{png,pdf}, a caption file, and
outputs/tables/motif_cpg_classes.tsv.
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FuncFormatter

from gcrep import figstyle as FS
from gcrep import layout
from gcrep.motifs import canonical, cpg_per_unit, gc_fraction, motif_classes, primitive_root

NAME = "fig01_motif_cpg_and_length_ladder"

# (motif as named in the source, display label, group, label offset in points)
HIGHLIGHTS = [
    ("CGG", "CGG/CCG/GCC class\n(FMR1, AFF3, DIP2B, LINGO3, ...)", "methylated", (-8, 8)),
    ("GGGGCC", "GGGGCC (C9orf72)", "methylated", (-8, 4)),
    ("CG", "CG", "mSTR_enriched", (-7, 0)),
    ("ACGC", "ACGC", "mSTR_enriched", (-7, 0)),
    ("CCCC", "CCCC", "mSTR_enriched", (-7, 7)),
    ("CAG", "CAG/CTG (HTT, TCF4)", "cpg_free", (-6, 24)),
    ("GAA", "GAA (FXN)", "cpg_free", (-6, 11)),
]
GROUP_LABEL = {
    "methylated": "Methylated when expanded",
    "mSTR_enriched": "mSTR-enriched motifs",
    "cpg_free": "Disease motifs without CpG",
}


def panel_a(ax, classes: pd.DataFrame) -> None:
    ax.scatter(classes["gc_fraction"], classes["cpg_per_bp"], s=9, color=FS.STATE_COLOR["background"],
               alpha=0.6, linewidths=0, label="Other motif classes", zorder=1)
    drawn = set()
    for motif, label, group, offset in HIGHLIGHTS:
        root = primitive_root(motif)
        x = gc_fraction(root)
        y = cpg_per_unit(root) / len(root)
        marker = {"methylated": "o", "mSTR_enriched": "D", "cpg_free": "s"}[group]
        ax.scatter([x], [y], s=34, marker=marker, color=FS.STATE_COLOR[group], zorder=3,
                   label=GROUP_LABEL[group] if group not in drawn else None)
        drawn.add(group)
        ha = "center" if offset[0] == 0 else ("right" if offset[0] < 0 else "left")
        leader = dict(arrowstyle="-", lw=0.5, color=FS.GREY["mid"], shrinkA=0, shrinkB=3) if offset[1] >= 11 else None
        ax.annotate(label, (x, y), xytext=offset, textcoords="offset points", ha=ha, va="center",
                    fontsize=FS.SIZE_SMALL, color="black", zorder=4, arrowprops=leader)
    ax.set_xlim(0, 1.04)
    ax.set_ylim(-0.03, 0.55)
    ax.set_xlabel("GC fraction of repeat unit")
    ax.set_ylabel("CpG dinucleotides per bp (tiled repeat)")
    ax.set_title(f"Motif classes, 1-6 bp unit (N = {len(classes)})", loc="left")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2, frameon=False,
              handletextpad=0.3, columnspacing=1.0)


def panel_b(ax) -> None:
    rows = ["FMR1 (CGG)", "BCLAF3 (CCG)", "DIP2B (CCG)", "FAM193B (CGG)", "LINGO3 (GCC)"]
    ypos = {name: len(rows) - 1 - i for i, name in enumerate(rows)}
    h, lift = 0.30, 0.26
    c = FS.STATE_COLOR

    def bar(name, lo, hi, color):
        ax.barh(ypos[name], hi - lo, left=lo, height=h, color=color, zorder=2)

    def note(name, x, text, ha="left"):
        ax.text(x, ypos[name] + lift, text, ha=ha, va="bottom", fontsize=FS.SIZE_SMALL)

    bar("FMR1 (CGG)", 200, 2000, c["methylated"])
    note("FMR1 (CGG)", 200, "full mutation, methylated (above ~200)")
    bar("BCLAF3 (CCG)", 117, 172, c["threshold_zone"])
    note("BCLAF3 (CCG)", 117, "threshold lies between 117 and 172")
    bar("DIP2B (CCG)", 200, 1200, c["not_methylated"])
    note("DIP2B (CCG)", 200, "one mosaic full mutation, not hypermethylated")
    ax.scatter([675], [ypos["FAM193B (CGG)"]], s=40, color=c["methylated"], zorder=3)
    note("FAM193B (CGG)", 675, "675 units hypermethylated (1 individual)", ha="right")
    y = ypos["LINGO3 (GCC)"]
    ax.annotate("", xy=(110, y), xytext=(31, y), zorder=3,
                arrowprops=dict(arrowstyle="-|>", color=c["methylated"], lw=2.2, shrinkA=0, shrinkB=0))
    note("LINGO3 (GCC)", 31, "methylation rises with length from ~31 units (internal)")

    ax.set_xscale("log")
    ax.set_xlim(10, 2000)
    ax.xaxis.set_major_locator(FixedLocator([10, 30, 100, 300, 1000]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(v)}"))
    ax.set_ylim(-0.6, len(rows) - 0.35)
    ax.set_yticks([ypos[r] for r in rows])
    ax.set_yticklabels(rows)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Repeat units (log scale)")
    ax.set_title("Reported methylation vs repeat length", loc="left")
    handles = [
        Patch(color=c["methylated"], label="methylated"),
        Patch(color=c["not_methylated"], label="not hypermethylated"),
        Patch(color=c["threshold_zone"], label="threshold interval"),
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=3,
              frameon=False, handlelength=1.2, columnspacing=1.2)


def main() -> None:
    layout.ensure()
    FS.apply_style()
    classes = pd.DataFrame(motif_classes(6))
    classes.to_csv(layout.TABLES / "motif_cpg_classes.tsv", sep="\t", index=False)

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(7.4, 3.4), gridspec_kw={"width_ratios": [1, 1.15], "wspace": 0.55})
    panel_a(ax_a, classes)
    panel_b(ax_b)
    FS.panel_letter(ax_a, "A")
    FS.panel_letter(ax_b, "B")
    png, pdf = FS.save(fig, layout.FIGURES / NAME)
    plt.close(fig)

    caption = layout.FIGURES / f"{NAME}_caption.md"
    caption.write_text(
        "Figure 1. (A) All primitive repeat-unit classes of 1-6 bp (rotations and reverse complements merged), "
        f"N = {len(classes)}, by GC fraction and CpG dinucleotides per bp when tiled head to tail. "
        "Highlighted: motifs with reported methylation when expanded, motifs enriched among methylation-associated STRs "
        "(mSTR; Genome Res 2023), and expansion-disease motifs without CpG. "
        "(B) Reported methylation transitions by repeat units at example loci. FMR1: full mutation above ~200 units. "
        "BCLAF3: threshold between 117 and 172 repeats (Genome Med 2026). DIP2B: one full mutation of 200-1,200 CCG repeats "
        "without hypermethylation (Nat Commun 2026). FAM193B: one 675-unit allele hypermethylated (METAFORA, medRxiv 2026). "
        "LINGO3: internal All of Us observation; no counts shown. Literature values come from paper excerpts and need "
        "verification against the full texts (see docs/prior_art.md). Aggregate and literature data only.\n"
    )
    print(png, pdf, caption, sep="\n")


if __name__ == "__main__":
    main()
