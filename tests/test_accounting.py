import copy

import numpy as np
import pytest

from src.ensemble.accounting import AccountingError, build_audit, check_invariants, write_audit
from src.ensemble.agreement import agreement_table
from src.ensemble.calibration import assign_tiers, quantile_thresholds
from src.ensemble.confidence import score_table
from src.ensemble.harmonization import harmonize
from src.ensemble.refinement import STRATEGIES, refine
from src.evaluation.simulate import simulate_dataset


def _audit(df, tools, strategy, rel=None):
    comp = score_table(df, tools=tools)
    tiers = assign_tiers(comp["confidence"], quantile_thresholds(comp["confidence"]))
    dec = refine(df, comp, tiers, strategy, tools, rel)
    return build_audit(df, agreement_table(df, tools), tiers, dec, tools)


@pytest.mark.parametrize("seed", range(8))
@pytest.mark.parametrize("strategy", STRATEGIES)
def test_invariants_hold_on_random_datasets(seed, strategy, tools):
    rng = np.random.default_rng(seed)
    sim = simulate_dataset(int(rng.integers(3, 10)), int(rng.integers(5, 40)), seed=seed,
                           tool_unassigned=tuple(rng.uniform(0, .5, 3)),
                           tool_accuracy=tuple(rng.uniform(.3, .99, 3)))
    df = harmonize(sim, tools)
    a = _audit(df, tools, strategy, {t: float(rng.uniform(.1, 1)) for t in tools} if strategy == "adaptive_refinement" else None)
    n = len(df)
    assert a["stage_1_input"]["input_contigs"] == n
    assert sum(a["stage_3_agreement"].values()) == n
    assert sum(a["stage_4_confidence"].values()) == n


def test_selected_tool_counts_match_final_assigned(sim, tools):
    a = _audit(harmonize(sim, tools), tools, "adaptive_refinement")
    s5 = a["stage_5_refinement"]
    assert sum(s5["selected_from_tool"].values()) == s5["final_assigned"]


def test_tampered_audit_is_caught(sim, tools):
    a = _audit(harmonize(sim, tools), tools, "consensus")
    for path, delta in [(("stage_1_input", "input_contigs"), 1),
                        (("stage_4_confidence", "HIGH"), 3),
                        (("stage_5_refinement", "retained"), -1),
                        (("stage_3_agreement", "none"), 2)]:
        bad = copy.deepcopy(a)
        bad[path[0]][path[1]] += delta
        with pytest.raises(AccountingError):
            check_invariants(bad)
    bad = copy.deepcopy(a)
    bad["stage_5_refinement"]["final_assigned"] = bad["stage_2_binners"]["assigned_by_any_tool"] + 1
    bad["stage_5_refinement"]["final_unassigned"] -= 1
    with pytest.raises(AccountingError, match="forced"):
        check_invariants(bad)


def test_write_audit(tmp_path, sim, tools):
    a = _audit(harmonize(sim, tools), tools, "consensus")
    jp, mp = write_audit(a, tmp_path / "x")
    import json
    assert json.loads(jp.read_text())["stage_1_input"]["input_contigs"] == len(sim)
    assert "stage_5_refinement" in mp.read_text()
