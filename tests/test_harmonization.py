import numpy as np
import pandas as pd
import pytest

from src.ensemble.harmonization import HarmonizationError, harmonize, merge_tool_tables
from tests.conftest import make_df


def test_unassigned_tokens_become_nan(tools):
    df = make_df([("1", "-1", "NA"), ("2.0", "", None), ("x", "unbinned", "nan")])
    out = harmonize(df, tools)
    assert out.loc[0, tools[0]] == "1" and out.loc[1, tools[0]] == "2"  # 2.0 -> "2"
    assert out[tools[1]].isna().all() and out[tools[2]].isna().all() or out.loc[0, tools[2]] is np.nan


def test_missing_column_and_id(tools):
    with pytest.raises(HarmonizationError, match="contig_id"):
        harmonize(pd.DataFrame({"a": [1]}), tools)
    with pytest.raises(HarmonizationError, match="missing tool"):
        harmonize(pd.DataFrame({"contig_id": ["a"], tools[0]: ["1"]}), tools)


def test_empty_and_duplicates(tools):
    with pytest.raises(HarmonizationError, match="empty"):
        harmonize(make_df([]), tools)
    df = make_df([("1", "1", "1"), ("1", "1", "1")])
    df["contig_id"] = "same"
    with pytest.raises(HarmonizationError, match="duplicated"):
        harmonize(df, tools)
    df = make_df([("1", "1", "1")]); df["contig_id"] = "  "
    with pytest.raises(HarmonizationError, match="empty contig_id"):
        harmonize(df, tools)


def test_input_not_mutated(tools):
    df = make_df([("1", "-1", "2")])
    before = df.copy()
    harmonize(df, tools)
    pd.testing.assert_frame_equal(df, before)


def test_merge_tool_tables_keeps_every_contig():
    contigs = ["a", "b", "c"]
    t1 = pd.DataFrame({"c": ["a", "b"], "b": ["1", "1"]})
    t2 = pd.DataFrame({"c": ["c"], "b": ["9"]})
    out = merge_tool_tables({"t1": t1, "t2": t2}, contigs)
    assert list(out["contig_id"]) == contigs
    assert out["t1"].isna().tolist() == [False, False, True]


def test_merge_rejects_unknown_and_double_assignment():
    with pytest.raises(HarmonizationError, match="not in the assembly"):
        merge_tool_tables({"t": pd.DataFrame({"c": ["zzz"], "b": ["1"]})}, ["a"])
    with pytest.raises(HarmonizationError, match="more than one bin"):
        merge_tool_tables({"t": pd.DataFrame({"c": ["a", "a"], "b": ["1", "2"]})}, ["a"])
