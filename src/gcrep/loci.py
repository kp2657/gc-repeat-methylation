"""Locus annotation and the GC-rich definition. Cutoffs come from config and must be set explicitly."""

from __future__ import annotations

from pathlib import Path

import yaml

_REQUIRED = ("min_gc_fraction", "min_cpg_count", "motif_must_contain_cpg")


def gc_fraction(seq: str) -> float:
    seq = seq.upper()
    if not seq:
        raise ValueError("empty sequence")
    return sum(base in "GC" for base in seq) / len(seq)


def cpg_count(seq: str) -> int:
    """Number of CpG dinucleotides on the given strand (CG occurrences)."""
    return seq.upper().count("CG")


def motif_has_cpg(motif: str) -> bool:
    """True if the repeat contains a CpG when tiled head to tail (handles CGG, GCC, CCG, GGC, ...)."""
    motif = motif.upper()
    return "CG" in (motif + motif)


def load_gc_rich_cutoffs(config_path: str | Path) -> dict:
    """Read cutoffs from project.yaml; refuse to run while any is unset (null)."""
    with open(config_path) as fh:
        cfg = yaml.safe_load(fh)
    cutoffs = cfg["gc_rich"]
    unset = [k for k in _REQUIRED if cutoffs.get(k) is None]
    if unset:
        raise ValueError(f"GC-rich cutoffs not frozen in {config_path}: {unset}")
    return cutoffs


def is_gc_rich(span_seq: str, motif: str, cutoffs: dict) -> bool:
    """Apply the frozen definition to one locus (span sequence plus repeat motif)."""
    if cutoffs["motif_must_contain_cpg"] and not motif_has_cpg(motif):
        return False
    return gc_fraction(span_seq) >= cutoffs["min_gc_fraction"] and cpg_count(span_seq) >= cutoffs["min_cpg_count"]
