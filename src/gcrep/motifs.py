"""Repeat-motif classes and their CpG content.

Two motifs are the same class if one is a rotation and/or reverse complement of the other
(CGG, CCG, GCC, GGC, GCG, CGC are one class). CpG is its own reverse complement, so the CpG
count per bp is the same on both strands.
"""

from __future__ import annotations

from itertools import product

_COMP = str.maketrans("ACGT", "TGCA")


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def rotations(seq: str) -> list[str]:
    return [seq[i:] + seq[:i] for i in range(len(seq))]


def canonical(motif: str) -> str:
    """Lexicographically smallest rotation of the motif or of its reverse complement."""
    motif = motif.upper()
    return min(rotations(motif) + rotations(revcomp(motif)))


def is_primitive(motif: str) -> bool:
    """True if the motif is not itself a repeat of a shorter unit (CGCG is not primitive)."""
    n = len(motif)
    return not any(n % d == 0 and motif == motif[:d] * (n // d) for d in range(1, n))


def primitive_root(motif: str) -> str:
    """Shortest unit that tiles to the motif (CCCC -> C, CGCG -> CG)."""
    motif = motif.upper()
    n = len(motif)
    for d in range(1, n + 1):
        if n % d == 0 and motif == motif[:d] * (n // d):
            return motif[:d]
    return motif


def cpg_per_unit(motif: str) -> int:
    """CpG dinucleotides per repeat unit when tiled head to tail (counts the junction)."""
    doubled = motif.upper() * 2
    return sum(doubled[i : i + 2] == "CG" for i in range(len(motif)))


def gc_fraction(motif: str) -> float:
    motif = motif.upper()
    return sum(b in "GC" for b in motif) / len(motif)


def motif_classes(max_unit: int = 6) -> list[dict]:
    """All primitive motif classes of unit length 1..max_unit with GC and CpG content."""
    seen: dict[str, dict] = {}
    for k in range(1, max_unit + 1):
        for letters in product("ACGT", repeat=k):
            motif = "".join(letters)
            if not is_primitive(motif):
                continue
            key = canonical(motif)
            if key in seen:
                continue
            seen[key] = {
                "class": key,
                "unit_bp": k,
                "gc_fraction": gc_fraction(key),
                "cpg_per_unit": cpg_per_unit(key),
                "cpg_per_bp": cpg_per_unit(key) / k,
            }
    return sorted(seen.values(), key=lambda r: (r["unit_bp"], r["class"]))
