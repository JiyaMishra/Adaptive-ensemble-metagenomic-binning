"""The legacy skew-IQR rule and src.ensemble.legacy must give identical thresholds and tiers (one definition)."""
import importlib.util, sys
from pathlib import Path
import numpy as np
import pytest
from src.ensemble.legacy import legacy_thresholds, legacy_tiers

ROOT = Path(__file__).resolve().parents[1]


def _engine():
    sys.path.insert(0, str(ROOT / "framework/src/models")); sys.path.insert(0, str(ROOT / "framework/src"))
    spec = importlib.util.spec_from_file_location("ce", ROOT / "framework/src/models/confidence_engine.py")
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


@pytest.mark.parametrize("seed", range(8))
@pytest.mark.parametrize("kind", ["beta_skew", "normal", "degenerate_iqr"])
def test_same_thresholds_and_tiers(seed, kind):
    rng = np.random.default_rng(seed)
    s = {"beta_skew": rng.beta(2, 6, 500), "normal": np.clip(rng.normal(.5, .1, 500), 0, 1),
         "degenerate_iqr": np.r_[np.full(400, .5), rng.random(100)]}[kind]
    ce = _engine(); old = ce.calculate_adaptive_thresholds(s); new = legacy_thresholds(s)
    assert new.low == pytest.approx(old["low_threshold"]) and new.high == pytest.approx(old["high_threshold"])
    tiers = legacy_tiers(s, new)
    cal = old
    assert [ce.confidence_category(x, cal) for x in s[:50]] == list(tiers[:50])
