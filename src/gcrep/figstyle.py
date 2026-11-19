"""Figure style for this project, mirroring the POAG v4 `palette.py` conventions.

- Okabe-Ito colours, fixed per meaning and identical in every figure (use STATE_COLOR).
- First available font of Nimbus Sans, Arial, Helvetica, Liberation Sans, DejaVu Sans.
- Text is clamped to 8 pt and 7 pt only; panel letters are bold 10 pt.
- PDF text stays live (fonttype 42; SVG fonttype none).
- save() writes the PNG and an editable PDF side by side. Do not call fig.savefig for final figures.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
from matplotlib import font_manager
from matplotlib.figure import Figure
from matplotlib.text import Text

OKABE_ITO = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "purple": "#CC79A7",
}
GREY = {"light": "#B3B3B3", "mid": "#999999", "dark": "#666666"}

# Meaning -> colour. Keep identical across figures.
STATE_COLOR = {
    "methylated": OKABE_ITO["vermillion"],
    "not_methylated": OKABE_ITO["blue"],
    "threshold_zone": OKABE_ITO["orange"],
    "mSTR_enriched": OKABE_ITO["green"],
    "cpg_free": GREY["dark"],
    "background": GREY["light"],
}

FONT_PREFERENCE = ["Nimbus Sans", "Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"]
SIZE_MAIN = 8
SIZE_SMALL = 7
SIZE_PANEL_LETTER = 10
PANEL_GID = "panel_letter"


def pick_font() -> str:
    available = {f.name for f in font_manager.fontManager.ttflist}
    for name in FONT_PREFERENCE:
        if name in available:
            return name
    return "DejaVu Sans"


def apply_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": pick_font(),
            "font.size": SIZE_SMALL,
            "axes.labelsize": SIZE_MAIN,
            "axes.titlesize": SIZE_MAIN,
            "xtick.labelsize": SIZE_SMALL,
            "ytick.labelsize": SIZE_SMALL,
            "legend.fontsize": SIZE_SMALL,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
        }
    )


def panel_letter(ax, letter: str) -> Text:
    """Bold 10 pt panel letter in the top-left of an axes."""
    return ax.text(
        -0.02, 1.08, letter, transform=ax.transAxes, fontsize=SIZE_PANEL_LETTER,
        fontweight="bold", va="bottom", ha="right", gid=PANEL_GID,
    )


def clamp_text(fig: Figure) -> None:
    """Force every text to 8 or 7 pt (panel letters exempt)."""
    for text in fig.findobj(Text):
        if text.get_gid() == PANEL_GID:
            continue
        text.set_fontsize(SIZE_MAIN if text.get_fontsize() >= 7.5 else SIZE_SMALL)


def save(fig: Figure, path: str | Path, dpi: int = 300) -> tuple[Path, Path]:
    """Write <stem>.png and <stem>.pdf next to each other. Returns both paths."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    clamp_text(fig)
    png, pdf = path.with_suffix(".png"), path.with_suffix(".pdf")
    fig.savefig(png, dpi=dpi, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf, bbox_inches="tight", facecolor="white")
    return png, pdf
