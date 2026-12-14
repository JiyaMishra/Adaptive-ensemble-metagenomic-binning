import numpy as np
import pandas as pd
import pytest

from src.ensemble.confidence import ConfidenceWeights, PRESETS, apply_weights, biological_consistency, score_table
from src.ensemble.harmonization import harmonize
from tests.conftest import make_df


def _feat(n, seed=0, **kw):
    r = np.random.default_rng(seed)
    return dict(coverage=r.normal(20, 1, n), gc_content=r.normal(50, 1, n),
                entropy=r.normal(1.9, .02, n), length=r.integers(2000, 9000, n), **kw)


def test_weights_validation():
    ConfidenceWeights(0.5, 0.35, 0.15)
    for bad in [(0.5, 0.5, 0.5), (-0.1, 0.6, 0.5), (np.nan, 0.5, 0.5), (0, 0, 0)]:
        with pytest.raises(ValueError):
            ConfidenceWeights(*bad)
    assert all(abs(sum(w.as_array()) - 1) < 1e-9 for w in PRESETS.values())
    w = ConfidenceWeights.from_array([2, 1, 1])
    assert abs(w.agreement - 0.5) < 1e-12
    with pytest.raises(ValueError):
        ConfidenceWeights.from_array([0, 0, 0])


def test_scores_in_unit_interval_and_zero_for_unassigned(sim, tools):
    df = harmonize(sim, tools)
    s = score_table(df, tools=tools)
    for c in ("A", "B", "V", "confidence"):
        assert s[c].between(0, 1).all(), c
    assert not s[["A", "B", "V", "confidence"]].isna().any().any()
    none = s["n_assigned"] == 0
    assert (s.loc[none, "confidence"] == 0).all()


def test_coverage_term_is_fraction_assigned(tools):
    df = harmonize(make_df([("a", "a", "a"), ("a", "a", None), ("a", None, None), (None, None, None)] * 3,
                           **_feat(12)), tools)
    s = score_table(df, tools=tools)
    assert np.allclose(s["V"].iloc[:4], [1, 2 / 3, 1 / 3, 0])


def test_single_tool_uses_prior(tools):
    df = harmonize(make_df([("a", None, None)] * 6, **_feat(6)), tools)
    s = score_table(df, tools=tools, single_tool_agreement=0.2)
    assert np.allclose(s["A"], 0.2)
    with pytest.raises(ValueError):
        score_table(df, tools=tools, single_tool_agreement=1.5)


def test_outlier_contig_scores_lower_biologically(tools):
    f = _feat(21)
    f["coverage"][0] = 500.0   # wild outlier in a bin of 21
    df = harmonize(make_df([("a", "a", "a")] * 21, **f), tools)
    b = biological_consistency(df, tools)
    # one extreme feature out of four lowers the mean, but does not zero it
    assert b.iloc[0] < b.iloc[1:].median() - 0.1


def test_small_bins_give_no_evidence(tools):
    df = harmonize(make_df([("a", "a", "a")] * 2, **_feat(2)), tools)
    assert biological_consistency(df, tools).isna().all()
    s = score_table(df, tools=tools)
    assert (s["B"] == 0).all()  # NaN treated as no evidence, never NaN output


def test_zero_variance_and_missing_features(tools):
    f = dict(coverage=[10.0] * 6, gc_content=[50.0] * 6, entropy=[1.9] * 6, length=[3000] * 6)
    df = harmonize(make_df([("a", "a", "a")] * 6, **f), tools)
    b = biological_consistency(df, tools)
    assert np.allclose(b, 1.0)
    df2 = harmonize(make_df([("a", "a", "a")] * 6), tools)  # no feature columns at all
    assert biological_consistency(df2, tools).isna().all()
    f["coverage"] = [np.nan] * 6
    df3 = harmonize(make_df([("a", "a", "a")] * 6, **f), tools)
    assert biological_consistency(df3, tools).notna().all()


def test_non_numeric_and_nonpositive_length(tools):
    f = _feat(6); f["length"] = ["x", 0, -5, 3000, 3000, 3000]
    df = harmonize(make_df([("a", "a", "a")] * 6, **f), tools)
    b = biological_consistency(df, tools)
    assert np.isfinite(b).all()


def test_apply_weights_reweights_without_recomputing(sim, tools):
    s = score_table(harmonize(sim, tools), tools=tools)
    s2 = apply_weights(s, ConfidenceWeights(1.0, 0.0, 0.0))
    exp = s["A"].where(s["n_assigned"] > 0, 0).clip(0, 1)
    assert np.allclose(s2["confidence"], exp)


def test_deterministic(sim, tools):
    df = harmonize(sim, tools)
    a = score_table(df, tools=tools); b = score_table(df.copy(), tools=tools)
    pd.testing.assert_frame_equal(a, b)
