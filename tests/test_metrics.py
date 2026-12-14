import numpy as np
import pandas as pd
import pytest

from src.evaluation.metrics import assignment_metrics, bin_quality, contig_correct, dominant_genome
from src.evaluation.statistics import paired_comparison, summarize


def test_perfect_binning():
    g = pd.Series(list("AAAABBBB")); L = pd.Series([1000] * 8)
    m = assignment_metrics(pd.Series(["x"] * 4 + ["y"] * 4), g, L)
    assert m["precision"] == m["recall"] == m["f1"] == 1 and m["ARI"] == 1 and m["NMI"] == 1
    assert m["HQ_MAGs"] == 2 and m["genome_recovery_rate"] == 1


def test_names_irrelevant_and_unassigned_penalised():
    g = pd.Series(list("AAAABBBB")); L = pd.Series([1000] * 8)
    labels = pd.Series(["q", "q", "q", None, "r", "r", "r", "r"])
    m = assignment_metrics(labels, g, L)
    assert m["precision"] == 1 and m["recall"] == 7 / 8 and m["assigned_fraction"] == 7 / 8


def test_contamination_and_completeness():
    g = pd.Series(list("AAAAAABBBB")); L = pd.Series([100] * 10)
    labels = pd.Series(["x"] * 6 + ["x"] * 2 + ["y"] * 2)  # x: 6 A + 2 B
    q = bin_quality(labels, g, L).set_index("bin")
    assert q.loc["x", "completeness"] == 1.0 and abs(q.loc["x", "contamination"] - 0.25) < 1e-12
    assert q.loc["x", "tier"] == "low"      # 25% contamination
    assert q.loc["y", "completeness"] == 0.5 and q.loc["y", "tier"] == "MQ"


def test_edge_cases():
    e = pd.Series([], dtype=object)
    m = assignment_metrics(e, e, pd.Series([], dtype=float))
    assert m["n_contigs"] == 0 and np.isnan(m["precision"])
    g = pd.Series(["A", "B"]); L = pd.Series([10, 10])
    m = assignment_metrics(pd.Series([None, None]), g, L)  # nothing assigned
    assert m["n_assigned"] == 0 and np.isnan(m["precision"]) and m["recall"] == 0
    m = assignment_metrics(pd.Series(["x", "x"]), pd.Series([None, None]), L)  # no truth
    assert m["n_with_truth"] == 0 and np.isnan(m["recall"])
    with pytest.raises(ValueError):
        assignment_metrics(pd.Series(["a"]), pd.Series(["A", "B"]), pd.Series([1, 1]))


def test_tie_resolution_deterministic():
    lab = pd.Series(["x", "x"]); g = pd.Series(["B", "A"]); L = pd.Series([10, 10])
    assert dominant_genome(lab, g, L)["x"] == "A"
    c = contig_correct(lab, g, L)
    assert c.tolist() == [0.0, 1.0]


def test_length_weighting_changes_dominant():
    lab = pd.Series(["x"] * 3); g = pd.Series(["A", "A", "B"]); L = pd.Series([10, 10, 1000])
    assert dominant_genome(lab, g, L)["x"] == "B"


def test_statistics():
    s = summarize([1, 2, 3, np.nan])
    assert s["n"] == 3 and s["mean"] == 2 and s["ci95_low"] < 2 < s["ci95_high"]
    assert summarize([])["n"] == 0
    assert summarize([5])["sd"] == 0
    r = paired_comparison([0.9, 0.8, 0.95, 0.85, 0.9, 0.92], [0.7, 0.75, 0.8, 0.7, 0.72, 0.8])
    assert r["mean_diff"] > 0 and r["ci95_low"] > 0 and r["wilcoxon_p"] < 0.1
    same = paired_comparison([1, 2, 3], [1, 2, 3])
    assert same["mean_diff"] == 0 and np.isnan(same["wilcoxon_p"]) and np.isnan(same["cohens_dz"])
    assert paired_comparison([1.0], [0.5])["n_pairs"] == 1
    assert paired_comparison([np.nan], [1.0])["n_pairs"] == 0
    with pytest.raises(ValueError):
        paired_comparison([1, 2], [1])
    r1, r2 = paired_comparison([1, 2, 3, 4], [2, 3, 4, 6], seed=1), paired_comparison([1, 2, 3, 4], [2, 3, 4, 6], seed=1)
    assert r1 == r2
