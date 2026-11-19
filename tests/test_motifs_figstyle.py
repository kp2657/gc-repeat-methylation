import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from gcrep import figstyle, layout
from gcrep.motifs import canonical, cpg_per_unit, gc_fraction, is_primitive, motif_classes


def test_cgg_class_is_one_class():
    assert {canonical(m) for m in ("CGG", "CCG", "GCC", "GGC", "GCG", "CGC")} == {canonical("CGG")}


def test_cag_ctg_one_class_and_cpg_free():
    assert canonical("CAG") == canonical("CTG")
    assert cpg_per_unit("CAG") == 0


def test_cpg_counts_include_junction():
    assert cpg_per_unit("CGG") == 1
    assert cpg_per_unit("GCC") == 1  # CpG at GCC|GCC junction
    assert cpg_per_unit("GGGGCC") == 1
    assert cpg_per_unit("CG") == 1 and cpg_per_unit("ACGC") == 1
    assert cpg_per_unit("CCCC") == 0


def test_primitive():
    assert is_primitive("CGG") and not is_primitive("CGCG") and not is_primitive("AA")


def test_class_counts():
    classes = motif_classes(6)
    by_k = {k: sum(c["unit_bp"] == k for c in classes) for k in range(1, 7)}
    assert by_k[1] == 2 and by_k[3] == 10
    assert all(0 <= c["gc_fraction"] <= 1 and c["cpg_per_bp"] <= 0.5 for c in classes)
    assert gc_fraction("CGG") == 1.0


def test_save_writes_png_and_pdf_and_clamps(tmp_path):
    figstyle.apply_style()
    fig, ax = plt.subplots()
    ax.set_xlabel("x")
    ax.set_title("t")
    ax.text(0.5, 0.5, "label", fontsize=12)
    figstyle.panel_letter(ax, "A")
    png, pdf = figstyle.save(fig, tmp_path / "f")
    assert png.exists() and pdf.exists()
    sizes = {t.get_fontsize() for t in fig.findobj(matplotlib.text.Text) if t.get_text() and t.get_gid() != figstyle.PANEL_GID}
    assert sizes <= {figstyle.SIZE_MAIN, figstyle.SIZE_SMALL}
    plt.close(fig)


def test_layout_paths():
    assert layout.FIGURES.name == "figures" and layout.WORK.name == "work"
