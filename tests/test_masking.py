import pandas as pd
import pytest

from gcrep.masking import assert_no_small_cells, mask_small_cells


def make():
    return pd.DataFrame(
        {"bin": ["<31", "31-40", "41-60", ">60"], "n": [500, 19, 20, 3], "mean_meth": [0.28, 0.36, 0.44, 0.64]}
    )


def test_masks_below_threshold_only():
    out = mask_small_cells(make(), "n", ["mean_meth"])
    assert out["n"].isna().tolist() == [False, True, False, True]
    assert out["mean_meth"].isna().tolist() == [False, True, False, True]
    assert out.loc[2, "n"] == 20  # exactly 20 is kept


def test_does_not_modify_input():
    df = make()
    mask_small_cells(df, "n", ["mean_meth"])
    assert df["n"].tolist() == [500, 19, 20, 3]


def test_missing_count_is_masked():
    df = make()
    df.loc[0, "n"] = None
    out = mask_small_cells(df, "n", ["mean_meth"])
    assert bool(out.loc[0, "mean_meth"] is pd.NA or pd.isna(out.loc[0, "mean_meth"]))


def test_unknown_column_raises():
    with pytest.raises(KeyError):
        mask_small_cells(make(), "nope", ["mean_meth"])


def test_assert_no_small_cells():
    with pytest.raises(ValueError):
        assert_no_small_cells(make(), "n")
    assert_no_small_cells(mask_small_cells(make(), "n", ["mean_meth"]), "n")
