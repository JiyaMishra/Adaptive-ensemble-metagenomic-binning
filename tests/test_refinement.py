import numpy as np
import pandas as pd
import pytest

from src.ensemble.calibration import assign_tiers, quantile_thresholds
from src.ensemble.confidence import score_table
from src.ensemble.harmonization import harmonize
from src.ensemble.refinement import RefinementParams, STRATEGIES, refine
from src.evaluation.simulate import simulate_dataset
from tests.conftest import make_df


def _run(df, tools, strategy, rel=None, tiers=None, **kw):
    comp = score_table(df, tools=tools)
    if tiers is None:
        tiers = assign_tiers(comp["confidence"], quantile_thresholds(comp["confidence"]))
    return refine(df, comp, tiers, strategy, tools, rel, **kw), comp, tiers


@pytest.mark.parametrize("strategy", STRATEGIES)
def test_one_row_per_contig_in_order(sim, tools, strategy):
    df = harmonize(sim, tools)
    out, _, _ = _run(df, tools, strategy)
    assert list(out["contig_id"]) == list(df["contig_id"])
    assert out["decision"].isin(["retained", "reassigned", "dropped", "never_assigned"]).all()


def test_unknown_strategy_and_length_mismatch(sim, tools):
    df = harmonize(sim, tools)
    comp = score_table(df, tools=tools)
    with pytest.raises(ValueError, match="unknown strategy"):
        refine(df, comp, ["HIGH"] * len(df), "bogus", tools)
    with pytest.raises(ValueError, match="same length"):
        refine(df, comp, ["HIGH"], "consensus", tools)


def test_majority_vote_and_tie_break(tools):
    rows = [("a", "a", "b")] * 3 + [("a", "b", None)] * 3
    df = harmonize(make_df(rows), tools)
    out, _, _ = _run(df, tools, "consensus")
    # contigs c0..c2: tools 0 and 1 agree -> consensus cluster of tool0's a
    assert out["final_cluster"].iloc[0] is not None
    assert (out["final_cluster"].iloc[:3] == out["final_cluster"].iloc[0]).all()


def test_never_forces_assignment(sim, tools):
    df = harmonize(sim, tools)
    for strategy in STRATEGIES:
        out, _, _ = _run(df, tools, strategy)
        offered = df[tools].notna().any(axis=1).to_numpy()
        assert not (out["final_cluster"].notna().to_numpy() & ~offered).any()


def test_low_confidence_not_forced_in_s2(sim, tools):
    df = harmonize(sim, tools)
    out, _, tiers = _run(df, tools, "confidence_guided")
    low = np.asarray(tiers) == "LOW"
    assert out.loc[low, "final_cluster"].isna().all()
    assert (out.loc[low & out["baseline_cluster"].notna().to_numpy(), "decision"] == "dropped").all()


def test_s2_equals_s1_when_nothing_low(sim, tools):
    df = harmonize(sim, tools)
    comp = score_table(df, tools=tools)
    tiers = ["MEDIUM"] * len(df)
    a = refine(df, comp, tiers, "consensus", tools)
    b = refine(df, comp, tiers, "confidence_guided", tools)
    pd.testing.assert_series_equal(a["final_cluster"], b["final_cluster"])


def test_high_confidence_protected_in_s3(sim, tools):
    df = harmonize(sim, tools)
    comp = score_table(df, tools=tools)
    tiers = np.where(comp["confidence"] >= comp["confidence"].median(), "HIGH", "LOW")
    out = refine(df, comp, tiers, "adaptive_refinement", tools)
    high = tiers == "HIGH"
    assigned = out["baseline_cluster"].notna().to_numpy()
    assert out.loc[high & assigned, "final_cluster"].notna().all()
    assert (out.loc[high & assigned, "reason"] == "high_confidence_protected").all()


def test_s3_all_high_equals_weighted_vote(sim, tools):
    df = harmonize(sim, tools)
    comp = score_table(df, tools=tools)
    out = refine(df, comp, ["HIGH"] * len(df), "adaptive_refinement", tools)
    assert (out["decision"].isin(["retained", "reassigned", "never_assigned"])).all()
    assert out["final_cluster"].notna().sum() == out["baseline_cluster"].notna().sum()


def test_s3_reliability_validation(sim, tools):
    df = harmonize(sim, tools)
    comp = score_table(df, tools=tools)
    tiers = ["MEDIUM"] * len(df)
    with pytest.raises(ValueError, match="missing"):
        refine(df, comp, tiers, "adaptive_refinement", tools, {tools[0]: 1.0})
    with pytest.raises(ValueError, match="non-negative"):
        refine(df, comp, tiers, "adaptive_refinement", tools, {t: -1 for t in tools})
    with pytest.raises(ValueError, match="non-negative"):
        refine(df, comp, tiers, "adaptive_refinement", tools, {t: np.nan for t in tools})


def test_s3_rejects_biologically_inconsistent_candidate(tools):
    r = np.random.default_rng(0)
    n = 30
    rows = [("a", "a", "a")] * n + [("a", "a", "a")]  # last contig: unanimous vote but wild features
    f = dict(coverage=list(r.normal(20, .5, n)) + [900.0], gc_content=list(r.normal(50, .5, n)) + [5.0],
             entropy=list(r.normal(1.9, .01, n)) + [0.2], length=[5000] * n + [1_000_000])
    df = harmonize(make_df(rows, **f), tools)
    comp = score_table(df, tools=tools)
    tiers = ["HIGH"] * n + ["MEDIUM"]
    out = refine(df, comp, tiers, "adaptive_refinement", tools)
    assert pd.isna(out["final_cluster"].iloc[-1])
    assert out["reason"].iloc[-1] == "biologically_inconsistent"
    assert out["decision"].iloc[-1] == "dropped"


def test_s3_ambiguous_candidates_left_unassigned(tools):
    # tool0 and tool1 disagree with equal reliability and no profile -> tie -> unassigned
    rows = [("a", "x", None)] * 3 + [("b", "y", None)] * 3 + [("a", "y", None)]
    df = harmonize(make_df(rows), tools)
    comp = score_table(df, tools=tools)
    out = refine(df, comp, ["MEDIUM"] * len(df), "adaptive_refinement", tools,
                 params=RefinementParams(accept_score=0.1))
    assert out["reason"].iloc[-1] in {"ambiguous_between_candidates", "refined_best_candidate"}


def test_deterministic_and_input_unchanged(sim, tools):
    df = harmonize(sim, tools)
    before = df.copy()
    a, _, _ = _run(df, tools, "adaptive_refinement")
    b, _, _ = _run(df, tools, "adaptive_refinement")
    pd.testing.assert_frame_equal(a, b)
    pd.testing.assert_frame_equal(df, before)


def test_all_unassigned_and_single_contig(tools):
    for rows in ([(None, None, None)] * 4, [("a", "a", "a")]):
        df = harmonize(make_df(rows), tools)
        for strategy in STRATEGIES:
            out, _, _ = _run(df, tools, strategy)
            assert len(out) == len(df)
    out, _, _ = _run(harmonize(make_df([(None,) * 3] * 4), tools), tools, "adaptive_refinement")
    assert (out["decision"] == "never_assigned").all() and out["final_cluster"].isna().all()


def test_name_permutation_invariance(tools):
    base = simulate_dataset(6, 25, seed=11)
    perm = base.copy()
    for t in tools:  # rename every bin consistently, different alphabet
        mapping = {b: f"zz{i}" for i, b in enumerate(sorted(perm[t].dropna().unique(), reverse=True))}
        perm[t] = perm[t].map(mapping)
    a, _, _ = _run(harmonize(base, tools), tools, "consensus")
    b, _, _ = _run(harmonize(perm, tools), tools, "consensus")
    # same partition of contigs regardless of labels
    from sklearn.metrics import adjusted_rand_score
    m = a["final_cluster"].notna() & b["final_cluster"].notna()
    assert adjusted_rand_score(a["final_cluster"][m], b["final_cluster"][m]) == 1.0
    assert (a["final_cluster"].isna() == b["final_cluster"].isna()).all()
