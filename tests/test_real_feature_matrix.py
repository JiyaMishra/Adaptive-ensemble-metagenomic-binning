"""Run the new scoring code on the repository's real ERR13958310 feature matrix
(with synthetic assignments, because real binner outputs are not committed)."""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from src.ensemble.accounting import build_audit
from src.ensemble.agreement import agreement_table
from src.ensemble.calibration import assign_tiers, quantile_thresholds
from src.ensemble.confidence import score_table
from src.ensemble.harmonization import harmonize
from src.ensemble.refinement import refine

FM = Path(__file__).resolve().parents[1] / "data/processed/ERR13958310_1500/featurematrix.csv"
pytestmark = pytest.mark.skipif(not FM.exists(), reason="feature matrix not present")


def test_real_features_flow_through_pipeline(tools):
    f = pd.read_csv(FM, usecols=["contig_id", "length", "coverage", "gc_content", "entropy"]).head(1500)
    rng = np.random.default_rng(0)
    for t in tools:
        lab = pd.qcut(f["coverage"] + rng.normal(0, f["coverage"].std() * .2, len(f)), 40,
                      labels=False, duplicates="drop").astype(float)
        lab[rng.random(len(f)) < .1] = np.nan
        f[t] = lab
    df = harmonize(f, tools)
    comp = score_table(df, tools=tools)
    tiers = assign_tiers(comp["confidence"], quantile_thresholds(comp["confidence"]))
    dec = refine(df, comp, tiers, "adaptive_refinement", tools)
    audit = build_audit(df, agreement_table(df, tools), tiers, dec, tools)
    assert audit["stage_1_input"]["input_contigs"] == 1500
    assert comp["confidence"].between(0, 1).all()
