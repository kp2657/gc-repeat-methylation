import pytest

from gcrep.loci import cpg_count, gc_fraction, is_gc_rich, load_gc_rich_cutoffs, motif_has_cpg


def test_gc_fraction_and_cpg():
    assert gc_fraction("CGGCGG") == 1.0
    assert gc_fraction("ATAT") == 0.0
    assert cpg_count("CGGCGG") == 2
    assert cpg_count("GCCGCC") == 1  # the CpG sits at the repeat junction: GCC|GCC


def test_motif_has_cpg_handles_rotation():
    for motif in ("CGG", "CCG", "GCG"):
        assert motif_has_cpg(motif)


def test_gcc_tiled_has_cpg_at_junction():
    # GCC GCC -> 'GCCGCC' contains 'CG' across the repeat junction
    assert motif_has_cpg("GCC")
    assert not motif_has_cpg("CAG")


def test_unset_cutoffs_refuse(tmp_path):
    cfg = tmp_path / "p.yaml"
    cfg.write_text("gc_rich:\n  min_gc_fraction: null\n  min_cpg_count: 5\n  motif_must_contain_cpg: true\n")
    with pytest.raises(ValueError, match="not frozen"):
        load_gc_rich_cutoffs(cfg)


def test_is_gc_rich():
    cutoffs = {"min_gc_fraction": 0.7, "min_cpg_count": 3, "motif_must_contain_cpg": True}
    assert is_gc_rich("CGG" * 10, "CGG", cutoffs)
    assert not is_gc_rich("CAG" * 10, "CAG", cutoffs)
    assert not is_gc_rich("CGGAAAAAAAAAAAAAAAAAAAAAAA", "CGG", cutoffs)  # GC fraction too low
