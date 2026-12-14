import numpy as np
import pytest

from src.ensemble.agreement import agreement_table, consensus_clusters, pair_jaccard
from src.ensemble.confidence import score_table
from src.ensemble.harmonization import harmonize
from src.ensemble.refinement import RefinementParams, refine
from src.evaluation.benchmarking import tune_on_validation
from src.evaluation.simulate import simulate_dataset, TOOLS
from tests.conftest import make_df


def test_containment_handles_split_bins(tools):
    # tool0 has one bin of 8; tool1 splits it into two bins of 4 -> Jaccard .5, containment 1
    rows = [("A", "x", None)] * 4 + [("A", "y", None)] * 4
    df = harmonize(make_df(rows), tools)
    assert np.allclose(pair_jaccard(df, tools[0], tools[1], "jaccard"), 0.5)
    assert np.allclose(pair_jaccard(df, tools[0], tools[1], "containment"), 1.0)
    # at tau .8 jaccard disagrees but containment merges the split into one consensus cluster
    assert (agreement_table(df, tools, 0.8, "jaccard")["category"] == "disagreement").all()
    assert (agreement_table(df, tools, 0.8, "containment")["category"] == "unanimous").all()
    cm = consensus_clusters(df, tools, 0.8, "containment")
    assert cm[(tools[0], "A")] == cm[(tools[1], "x")] == cm[(tools[1], "y")]


def test_unknown_overlap_rejected(tools):
    df = harmonize(make_df([("A", "A", "A")] * 3), tools)
    with pytest.raises(ValueError, match="overlap"):
        agreement_table(df, tools, 0.5, "dice")


def test_tuning_uses_validation_only_and_returns_valid_params():
    data = simulate_dataset(8, 30, seed=5, split_prob=0.3, merge_prob=0.1)
    df = harmonize(data, TOOLS)
    from src.ensemble.calibration import group_split
    tr, va, te = group_split(df["genome"], seed=5)
    pc, ps = tune_on_validation(df, TOOLS, va, __import__("src.ensemble.confidence", fromlist=["x"]).ConfidenceWeights(),
                                {t: 0.8 for t in TOOLS}, RefinementParams())
    assert pc.overlap in ("jaccard", "containment") and 0 < pc.tau <= 1
    assert ps.accept_score in (0.1, 0.2, 0.3, 0.4, 0.5)
    # changing ONLY test-genome labels must not change the tuned parameters
    d2 = data.copy()
    d2.loc[df.index[te], "genome"] = "G999"
    df2 = harmonize(d2, TOOLS)
    pc2, ps2 = tune_on_validation(df2, TOOLS, va, __import__("src.ensemble.confidence", fromlist=["x"]).ConfidenceWeights(),
                                  {t: 0.8 for t in TOOLS}, RefinementParams())
    assert (pc, ps) == (pc2, ps2)


def test_split_merge_simulator_changes_structure():
    plain = simulate_dataset(8, 30, seed=2)
    hard = simulate_dataset(8, 30, seed=2, split_prob=1.0, merge_prob=0.5)
    assert plain["metabat_bin"].nunique() <= 8
    assert hard["metabat_bin"].nunique() != plain["metabat_bin"].nunique()
