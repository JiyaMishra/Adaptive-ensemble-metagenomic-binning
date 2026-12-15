import numpy as np
import pandas as pd
import pytest

from src.ensemble.adaptation import AdaptationParams, adapt_over_batches, update_weights
from src.ensemble.confidence import ConfidenceWeights, score_table
from src.ensemble.harmonization import harmonize
from src.explainability.prediction_model import AssignmentConfidenceModel, FEATURES, build_features
from src.explainability.shap_analysis import explain_contig, faithfulness, shap_values
from src.resource_manager.routing import FAST, HEAVY, ResourceMonitor, route_contigs


def _toy(n=400, seed=0):
    r = np.random.default_rng(seed)
    X = pd.DataFrame(r.random((n, len(FEATURES))), columns=FEATURES)
    y = (X["A"] + 0.1 * r.random(n) > 0.55).astype(int)
    return X, y


def test_model_learns_and_shap_sums_to_prediction():
    X, y = _toy()
    m = AssignmentConfidenceModel(n_estimators=60, seed=1).fit(X, y)
    p = m.predict_proba(X)
    assert ((p >= 0) & (p <= 1)).all() and np.mean((p > .5) == y) > 0.9
    sv = shap_values(m, X.iloc[:50])
    assert sv.shape == (50, len(FEATURES))
    assert sv.abs().mean().idxmax() == "A"     # the feature that defines the label dominates
    assert "A" in explain_contig(sv.iloc[0], X.iloc[0], top=2)


def test_shap_additivity():
    X, y = _toy()
    m = AssignmentConfidenceModel(n_estimators=40, seed=1).fit(X, y)
    sv = shap_values(m, X.iloc[:30])
    import shap
    expected = shap.TreeExplainer(m.model).expected_value
    expected = float(np.ravel(expected)[-1])
    assert np.allclose(sv.sum(axis=1) + expected, m.predict_proba(X.iloc[:30]), atol=1e-6)


def test_faithfulness_beats_random():
    X, y = _toy()
    m = AssignmentConfidenceModel(n_estimators=60, seed=1).fit(X, y)
    sample = X.iloc[:150]
    f = faithfulness(m, sample, shap_values(m, sample), k=2)
    assert f["faithful"] is True and f["top_k_change"] > f["random_k_change"]


def test_constant_model_edge_cases():
    X, _ = _toy(20)
    m = AssignmentConfidenceModel().fit(X, np.ones(20, int))
    assert (m.predict_proba(X) == 1.0).all()
    assert (shap_values(m, X) == 0).all().all()
    assert np.isnan(faithfulness(m, X, shap_values(m, X))["top_k_change"])
    with pytest.raises(ValueError):
        AssignmentConfidenceModel().fit(X, np.ones(3, int))
    with pytest.raises(RuntimeError):
        AssignmentConfidenceModel().predict_proba(X)


def test_build_features_handles_missing_columns(sim, tools):
    df = harmonize(sim, tools)
    comp = score_table(df, tools=tools)
    X = build_features(comp, df.drop(columns=["entropy", "length"]))
    assert list(X.columns) == list(FEATURES) and not X.isna().any().any()


def test_adaptation_bounded_and_normalised():
    rng = np.random.default_rng(0)
    n = 2000
    comp = pd.DataFrame({"A": rng.random(n), "B": rng.random(n), "V": rng.random(n), "n_assigned": 3})
    y = (comp["A"] > .5).astype(int).to_numpy()
    p = AdaptationParams(batch_size=200, learning_rate=0.5, w_min=0.1, w_max=0.7)
    w, hist = adapt_over_batches(ConfidenceWeights(), comp, y, p)
    assert abs(sum(w.as_array()) - 1) < 1e-9
    assert (hist[["agreement", "biological", "coverage"]].to_numpy() >= 0.1 - 1e-9).all()
    assert (hist[["agreement", "biological", "coverage"]].to_numpy() <= 0.7 + 1e-9).all()
    assert w.agreement > ConfidenceWeights().agreement   # A is the informative signal
    assert len(hist) == 1 + 10


def test_adaptation_no_signal_leaves_weights():
    comp = pd.DataFrame({"A": [.5] * 10, "B": [.5] * 10, "V": [1.0] * 10, "n_assigned": 3})
    w0 = ConfidenceWeights()
    p = AdaptationParams()
    assert update_weights(w0, comp, np.ones(10), p) == w0           # one class
    assert update_weights(w0, comp, np.array([0, 1] * 5), p) == w0  # constant components
    assert update_weights(w0, comp.iloc[:1], np.ones(1), p) == w0   # too small


@pytest.mark.parametrize("kw", [dict(learning_rate=0), dict(learning_rate=2), dict(w_min=.5, w_max=.4),
                                dict(w_min=.4, w_max=.9), dict(w_max=.3), dict(batch_size=1)])
def test_adaptation_param_validation(kw):
    with pytest.raises(ValueError):
        AdaptationParams(**kw)


def test_routing_each_contig_once_and_budget():
    tiers = ["HIGH"] * 5 + ["MEDIUM"] * 10 + ["LOW"] * 5
    r = route_contigs(tiers, memory_budget_mb=0.5, heavy_cost_mb_per_contig=0.05)  # capacity 10
    assert len(r) == 20 and set(r["route"]) == {FAST, HEAVY}
    assert (r["route"] == HEAVY).sum() == 10
    assert (r["route"].iloc[:5] == FAST).all()
    assert r["deferred_by_budget"].sum() == 5            # deferred, never dropped
    big = route_contigs(tiers, 1e6)
    assert (big["route"] == HEAVY).sum() == 15 and not big["deferred_by_budget"].any()
    assert len(route_contigs([], 1)) == 0
    for bad in [(0, .05), (1, 0), (-1, 1)]:
        with pytest.raises(ValueError):
            route_contigs(tiers, *bad)


def test_resource_monitor_measures_real_work():
    with ResourceMonitor() as m:
        a = np.ones((1000, 1000))
        a.sum()
    assert m.runtime_seconds > 0 and m.peak_python_mb > 1 and m.peak_rss_mb > 0
    assert {"runtime_seconds", "cpu_seconds", "cpu_utilization", "peak_python_mb", "peak_rss_mb"} <= set(m.as_dict())
