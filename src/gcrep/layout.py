"""Output locations. Import these; never spell output paths in other modules.

outputs/tables/   aggregate, shareable tables
outputs/figures/  every figure (png + pdf), composed/ for assembled multi-panel figures
outputs/work/     person-level files and caches. Workbench only, gitignored.
"""

from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUTPUTS = ROOT / "outputs"
FIGURES = OUTPUTS / "figures"
TABLES = OUTPUTS / "tables"
WORK = OUTPUTS / "work"


def ensure() -> None:
    for path in (FIGURES, TABLES, WORK):
        path.mkdir(parents=True, exist_ok=True)
