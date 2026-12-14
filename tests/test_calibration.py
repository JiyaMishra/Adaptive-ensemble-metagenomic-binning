import numpy as np
import pandas as pd
import pytest

from src.ensemble.calibration import (Thresholds, assign_tiers, auroc, expected_calibration_error, group_split,
                                      quantile_thresholds, supervised_thresholds, tool_reliability,
                                      weight_experiments)


def test_quantile_thresholds_and_tiers():
    s = np.linspace(0, 1, 101)
    th = quantile_thresholds(s)
    t = assign_tiers(s, th)
    assert set(t) == {"HIGH", "MEDIUM", "LOW"}
    assert (t == "HIGH").sum() + (t == "MEDIUM").sum() + (t == "LOW").sum() == len(s)
    assert (assign_tiers(s, th) == t).all()  # reproducible


def test_degenerate_scores_all_medium():
    s = np.full(20, 0.5)
    th = quantile_thresholds(s)
    assert th.low == th.high
    assert (assign_tiers(s, th) == "MEDIUM").all()


def test_threshold_edge_cases():
    with pytest.raises(ValueError):
        quantile_thresholds([])
    with pytest.raises(ValueError):
        quantile_thresholds([np.nan, np.inf][:1])
    with pytest.raises(ValueError):
        Thresholds(0.9, 0.1, "bad")
    with pytest.raises(ValueError):
        quantile_thresholds([0.1, 0.2], low_q=0.9, high_q=0.1)


def test_supervised_thresholds_precision():
    rng = np.random.default_rng(0)
    s = rng.random(2000)
    y = (rng.random(2000) < s).astype(int)  # higher score -> more likely correct
    th = supervised_thresholds(s, y, target_precision=0.85)
    hi = y[s >= th.high]
    assert hi.mean() >= 0.8 and th.low <= th.high
    # single-class / all-wrong must not crash
    th2 = supervised_thresholds(s, np.zeros(2000, int), 0.9)
    assert th2.low <= th2.high
    with pytest.raises(ValueError):
        supervised_thresholds([], [])


def test_auroc_and_ece():
    assert auroc([0.1, 0.2, 0.8, 0.9], [0, 0, 1, 1]) == 1.0
    assert auroc([0.9, 0.8, 0.2, 0.1], [0, 0, 1, 1]) == 0.0
    assert auroc([0.5] * 4, [0, 1, 0, 1]) == 0.5
    assert np.isnan(auroc([0.1, 0.2], [1, 1]))
    assert expected_calibration_error([1, 1, 0, 0], [1, 1, 0, 0]) == 0
    assert expected_calibration_error([1.0], [0]) == 1.0
    assert np.isnan(expected_calibration_error([], []))


def test_group_split_no_leakage_and_deterministic():
    groups = np.repeat([f"g{i}" for i in range(12)], 5)
    tr, va, te = group_split(groups, seed=1)
    gs = [set(groups[i]) for i in (tr, va, te)]
    assert not (gs[0] & gs[1]) and not (gs[0] & gs[2]) and not (gs[1] & gs[2])
    assert len(tr) + len(va) + len(te) == len(groups)
    assert all(len(x) for x in (tr, va, te))
    tr2, _, _ = group_split(groups, seed=1)
    assert (tr == tr2).all()
    with pytest.raises(ValueError):
        group_split(["a", "b"], seed=1)
    with pytest.raises(ValueError):
        group_split(groups, fractions=(0.5, 0.5, 0.5))
    # exactly 3 groups still works
    a, b, c = group_split(["a", "b", "c"] * 2)
    assert len(a) and len(b) and len(c)


def test_weight_experiments_table():
    rng = np.random.default_rng(3)
    n = 300
    comp = pd.DataFrame({"A": rng.random(n), "B": rng.random(n), "V": rng.choice([1/3, 2/3, 1], n),
                         "n_assigned": 3})
    y = (comp["A"] + 0.2 * rng.random(n) > 0.6).astype(int).to_numpy()
    res = weight_experiments(comp, y)
    assert {"E1_original", "E2_equal", "E3_agreement_heavy", "E4_biology_heavy", "E5_learned"} <= set(res.experiment)
    best = res.set_index("experiment")["auroc"]
    assert best["E3_agreement_heavy"] > best["E4_biology_heavy"]  # A drives the label
    assert abs(res.attrs["corr_A_V"]) < 0.3
    # learned weights sum to 1
    r = res[res.experiment == "E5_learned"].iloc[0]
    assert abs(r.w_agreement + r.w_biological + r.w_coverage - 1) < 1e-9


def test_weight_experiments_one_class_skips_learned():
    comp = pd.DataFrame({"A": [.1, .9] * 10, "B": [.5] * 20, "V": [1.0] * 20, "n_assigned": 3})
    res = weight_experiments(comp, np.ones(20, int))
    assert "E5_learned" not in set(res.experiment)
    assert res["auroc"].isna().all()


def test_tool_reliability_smoothing():
    r = tool_reliability(None, {"t": pd.Series([1.0, 1.0]), "u": pd.Series([], dtype=float)})
    assert 0.5 < r["t"] < 1 and r["u"] == 0.5
