import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from src import cli
from src.ensemble.calibration import assign_tiers
from src.ensemble.legacy import legacy_thresholds, legacy_tiers, reconcile

ROOT = Path(__file__).resolve().parents[1]


def _load(name, rel):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def test_legacy_selector_never_picks_tool_without_assignment():
    m = _load("cgr", "framework/src/models/confidence_guided_refinement.py")
    row = pd.Series({"contig_id": "c", "metabat_weight": .9, "maxbin_weight": .5, "vamb_weight": .4,
                     "metabat_bin": np.nan, "maxbin_bin": "7", "vamb_bin": "3"})
    out = m.select_final(row)
    assert out["selected_tool"] == "MaxBin2" and out["final_bin"] == "7"   # not the (higher-weight) MetaBAT2


def test_legacy_selector_tie_break_and_unassigned():
    m = _load("cgr2", "framework/src/models/confidence_guided_refinement.py")
    tie = pd.Series({"contig_id": "c", "metabat_weight": .5, "maxbin_weight": .5, "vamb_weight": .5,
                     "metabat_bin": "1", "maxbin_bin": "2", "vamb_bin": "3"})
    assert m.select_final(tie)["selected_tool"] == "MetaBAT2"           # documented priority
    none = pd.Series({"contig_id": "c", "metabat_weight": .5, "maxbin_weight": .5, "vamb_weight": .5,
                      "metabat_bin": np.nan, "maxbin_bin": np.nan, "vamb_bin": np.nan})
    o = m.select_final(none)
    assert o["selected_tool"] == "UNASSIGNED" and o["final_bin"] is None and o["confidence"] == 0.0
    nanw = tie.copy(); nanw["metabat_weight"] = np.nan
    assert m.select_final(nanw)["selected_tool"] == "MaxBin2"          # NaN weight treated as 0


def test_legacy_thresholds_semantics():
    s = np.concatenate([np.random.default_rng(0).beta(2, 5, 500)])      # positive skew
    th = legacy_thresholds(s)
    assert th.low < np.percentile(s, 25) and th.high == pytest.approx(np.percentile(s, 75))
    t = legacy_tiers(s, th)
    assert set(t) <= {"LOW", "MEDIUM", "HIGH"} and (t == "LOW").sum() < (assign_tiers(s, __import__("src.ensemble.calibration", fromlist=["x"]).quantile_thresholds(s)) == "LOW").sum()
    assert (legacy_tiers([0.5] * 10, legacy_thresholds([0.5] * 10)) == "MEDIUM").all()
    with pytest.raises(ValueError):
        legacy_thresholds([])


def _write(p, df):
    p.parent.mkdir(parents=True, exist_ok=True); df.to_csv(p, index=False)


def test_reconcile_reports_inconsistencies(tmp_path):
    r = tmp_path / "results"
    ens = pd.DataFrame({"contig_id": ["a", "b", "c", "d"], "metabat_bin": ["1", "1", None, None],
                        "maxbin_bin": [None] * 4, "vamb_bin": ["2", None, "2", None]})
    _write(r / "ensemble_dataframe.csv", ens)
    _write(r / "adaptive_decisions.csv", pd.DataFrame({"contig_id": list("abcd"), "selected_bin": ["1", "1", "2", None]}))
    _write(r / "ensemble" / "final_bins.csv", pd.DataFrame({"contig_id": list("abcd"), "selected_tool": ["MetaBAT2", "MaxBin2", "VAMB", "MaxBin2"],
                                                          "final_bin": ["1", "5", None, None]}))
    _write(tmp_path / "fm.csv", pd.DataFrame({"Contig_ID": [f"x{i}" for i in range(10)]}))
    rep = reconcile(r, tmp_path / "fm.csv")
    text = " | ".join(rep["findings"])
    assert "MaxBin2 assigned 0 contigs" in text and "dataset mismatch" in text
    assert "two different selectors disagree" in text and "did not assign" in text
    assert rep["files"]["selector_comparison"]["assigned_in_both"] == 2
    assert rep["files"]["final_bins_selected_tool_without_assignment"] == 2
    assert any("file missing" in f for f in rep["findings"])           # confidence_scores etc. absent


def test_reconcile_cli(tmp_path):
    r = tmp_path / "res"; r.mkdir()
    cli.main(["reconcile", "--results-dir", str(r), "--out", str(tmp_path / "o.json")])
    assert json.loads((tmp_path / "o.json").read_text())["findings"]


def test_legacy_ensemble_guard_rejects_foreign_contigs(tmp_path, monkeypatch):
    sys.path.insert(0, str(ROOT / "framework/src/models"))
    import ensemble_utils as eu
    feats = pd.DataFrame({"contig_id": ["a", "b"]})
    monkeypatch.setattr(eu, "load_feature_matrix", lambda: feats)
    monkeypatch.setattr(eu, "load_metabat", lambda: pd.DataFrame({"contig_id": ["zzz"], "metabat_bin": ["1"]}))
    monkeypatch.setattr(eu, "load_maxbin", lambda: pd.DataFrame(columns=["contig_id", "maxbin_bin"]))
    monkeypatch.setattr(eu, "load_vamb", lambda: pd.DataFrame(columns=["contig_id", "vamb_bin"]))
    with pytest.raises(ValueError, match="different datasets"):
        eu.build_ensemble_dataframe()
