# Figure conventions

These mirror the POAG v4 `palette.py`/`layout.py` rules so figures look the same across projects.
The code lives in `src/gcrep/figstyle.py` and `src/gcrep/layout.py`. Do not restyle in scripts.

- Paths come from `gcrep.layout` (`FIGURES`, `TABLES`, `WORK`, `ensure()`); never spell `outputs/...` elsewhere.
- Colours come from `figstyle.STATE_COLOR` (Okabe-Ito, one colour per meaning, identical in every figure).
- Text is 8 pt or 7 pt only; panel letters are bold 10 pt. `figstyle.save()` enforces this.
- Always save with `figstyle.save(fig, path)`: writes PNG (300 dpi) and an editable PDF with live text.
- Every figure states axis labels, units and N.
- Exportable figures and tables are aggregate only; no cell with a count of 20 or fewer; no person-level data.
- Person-level files and caches go under `outputs/work/` (gitignored, Workbench only).

## Figures

| Figure | Script | Notes |
| --- | --- | --- |
| fig01_motif_cpg_and_length_ladder | `scripts/fig01_motif_cpg_and_length_ladder.py` | Panel A is computed from motif sequence. Panel B uses literature values from paper excerpts; verify against full texts before citing. |
