"""Small-cell masking for aggregate outputs. All of Us rule: cells with count < 20 are masked."""

from __future__ import annotations

import pandas as pd

DEFAULT_THRESHOLD = 20


def mask_small_cells(
    df: pd.DataFrame,
    count_col: str,
    value_cols: list[str],
    threshold: int = DEFAULT_THRESHOLD,
) -> pd.DataFrame:
    """Return a copy where rows with count < threshold have the count and value columns set to NA.

    A masked count is reported as NA, not as a bound, so the true value cannot be recovered.
    Rows with a missing count are masked too.
    """
    if count_col not in df.columns:
        raise KeyError(f"count column {count_col!r} not in dataframe")
    missing = [c for c in value_cols if c not in df.columns]
    if missing:
        raise KeyError(f"value columns not in dataframe: {missing}")
    out = df.copy()
    small = out[count_col].isna() | (out[count_col] < threshold)
    out[count_col] = out[count_col].astype("Float64")
    for col in value_cols:
        out[col] = out[col].astype("Float64") if pd.api.types.is_numeric_dtype(out[col]) else out[col].astype("object")
    out.loc[small, [count_col, *value_cols]] = pd.NA
    return out


def assert_no_small_cells(df: pd.DataFrame, count_col: str, threshold: int = DEFAULT_THRESHOLD) -> None:
    """Raise if any non-missing count is below the threshold (use before writing an output)."""
    bad = df[count_col].dropna() < threshold
    if bad.any():
        raise ValueError(f"{int(bad.sum())} cells in {count_col!r} are below {threshold}; mask before writing")
