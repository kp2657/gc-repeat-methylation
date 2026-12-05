"""Single source of truth for figure colours, font and saving. Every figure imports this module.

Colours are fixed per score and identical in every figure: full, IOP, non-IOP, non-IOP VCDR, non-IOP RNFL (Okabe-Ito, colour-blind safe).
save() writes the PNG and a PDF next to it; PDF text is kept as live TrueType text (pdf.fonttype 42) so it can be edited in Illustrator."""
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager as _fm

FULL, IOP, NONIOP = "#009E73", "#0072B2", "#E69F00"
VCDR, RNFL = "#D55E00", "#CC79A7"
BOTH, NEITHER, MIXED = "#8C6D1F", "#B3B3B3", "#999999"      # shared VCDR+RNFL component, residual component, ambiguous SNP class
Z_COLOR = {"z_all": FULL, "all_z": FULL, "z_iop": IOP, "iop_z": IOP, "z_noniop": NONIOP, "noniop_z": NONIOP,
           "z_vcdr_high": VCDR, "z_vcdr_rest": NEITHER, "z_rnfl_high": RNFL, "z_rnfl_rest": NEITHER}
SCORE_COLOR = {"all": FULL, "iop": IOP, "noniop": NONIOP}
COMP_COLOR = {"vcdr_high": VCDR, "vcdr_rest": NEITHER, "rnfl_high": RNFL, "rnfl_rest": NEITHER}

_have = {f.name for f in _fm.fontManager.ttflist}
FONT = next((n for n in ("Nimbus Sans", "Arial", "Helvetica", "Liberation Sans", "DejaVu Sans") if n in _have), "DejaVu Sans")
matplotlib.rcParams.update({"font.family": FONT, "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
                            "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.it": FONT + ":italic", "mathtext.bf": FONT + ":bold", "mathtext.cal": FONT, "mathtext.tt": FONT, "mathtext.sf": FONT})


def save(fig, path, **kw) -> None:
    """Write `path` (png) and the same figure as an editable PDF next to it."""
    import pathlib as _p
    p = _p.Path(path)
    import matplotlib.text as _mt  # _clamp: two text sizes only (8 pt, 7 pt); 10 pt bold panel letters exempt
    for _t in fig.findobj(_mt.Text):
        _z = _t.get_fontsize()
        if _t.get_text().strip() in list("ABCDEF") and _z >= 9.5: continue
        _t.set_fontsize(8 if _z >= 7.75 else 7)
    fig.savefig(p, **kw)
    if p.suffix == ".png":
        kw.pop("dpi", None)
        fig.savefig(p.with_suffix(".pdf"), **kw)

matplotlib.rcParams.update({"axes.spines.top": False, "axes.spines.right": False})

matplotlib.rcParams.update({"font.size":8,"axes.labelsize":8,"axes.titlesize":8,"xtick.labelsize":7,"ytick.labelsize":7,"legend.fontsize":7,"figure.titlesize":8})
