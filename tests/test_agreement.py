import numpy as np
import pytest

from src.ensemble.agreement import agreement_table, consensus_clusters, pair_jaccard
from src.ensemble.harmonization import harmonize
from tests.conftest import make_df


def _h(rows, tools):
    return harmonize(make_df(rows), tools)


def test_bin_names_do_not_matter(tools):
    # same partition, completely different names per tool
    rows = [("a", "x", "p")] * 3 + [("b", "y", "q")] * 3
    t = agreement_table(_h(rows, tools), tools)
    assert (t["category"] == "unanimous").all()
    assert np.allclose(t["agreement"], 1.0)


def test_known_jaccard(tools):
    # tool0 bin A has c0..c3; tool1 bin X has c0..c1 -> J = 2/4
    rows = [("A", "X", None)] * 2 + [("A", "Y", None)] * 2
    j = pair_jaccard(_h(rows, tools), tools[0], tools[1])
    assert np.allclose(j, [0.5, 0.5, 0.5, 0.5])


def test_categories(tools):
    rows = ([("A", "A", "A")] * 4          # unanimous
            + [("B", "B", "Z")] * 4        # 2 of 3 agree
            + [("C", None, None)]          # single
            + [(None, None, None)]         # none
            + [(None, None, "Z")] * 12)    # makes tool2's Z bin much larger than B
    t = agreement_table(_h(rows, tools), tools)
    cats = t["category"].tolist()
    assert cats[:4] == ["unanimous"] * 4
    assert cats[4:8] == ["majority"] * 4   # tools 0,1 agree; tool 2 (J=4/16) dissents
    assert cats[8] == "single" and cats[9] == "none"
    assert np.isnan(t["agreement"].iloc[8]) and np.isnan(t["agreement"].iloc[9])


def test_total_disagreement(tools):
    # three tools, each splits contigs differently -> all pairs below tau
    rows = [("a", "p", "u"), ("a", "q", "v"), ("b", "p", "v"), ("b", "q", "u")]
    t = agreement_table(_h(rows, tools), tools, tau=0.9)
    assert (t["category"] == "disagreement").all()


def test_tau_validation(tools):
    with pytest.raises(ValueError):
        agreement_table(_h([("a", "a", "a")], tools), tools, tau=0)
    with pytest.raises(ValueError):
        agreement_table(_h([("a", "a", "a")], tools), tools, tau=1.5)


def test_single_tool_pipeline():
    df = harmonize(make_df([("a",), ("a",), (None,)], tools=("t1",)), ("t1",))
    t = agreement_table(df, ("t1",))
    assert t["category"].tolist() == ["single", "single", "none"]


def test_consensus_clusters_merge_and_deterministic(tools):
    rows = [("a", "x", "p")] * 3 + [("b", "y", "q")] * 3
    df = _h(rows, tools)
    m1 = consensus_clusters(df, tools)
    m2 = consensus_clusters(df.sample(frac=1, random_state=1).reset_index(drop=True), tools)
    assert m1 == m2
    assert m1[(tools[0], "a")] == m1[(tools[1], "x")] == m1[(tools[2], "p")]
    assert m1[(tools[0], "a")] != m1[(tools[0], "b")]


def test_all_unassigned_no_crash(tools):
    df = _h([(None, None, None)] * 3, tools)
    t = agreement_table(df, tools)
    assert (t["category"] == "none").all()
    assert consensus_clusters(df, tools) == {}
