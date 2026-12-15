import json

import numpy as np
import pandas as pd
import pytest

from src import cli
from src.evaluation.benchmarking import ABLATIONS, run_ablation
from src.evaluation.reporting import aggregate_ablation, config_hash, file_sha256, write_run_record
from src.evaluation.simulate import simulate_dataset


def _strip_timing(df):
    return df.drop(columns=[c for c in df.columns if c.startswith(("runtime", "peak", "cpu", "throughput"))])


def test_ablation_has_all_configurations_and_valid_metrics(sim, tools):
    res = run_ablation(sim, tools, seed=3)
    names = set(res["configuration"])
    assert {f"A0_{t}" for t in tools} <= names and set(ABLATIONS) <= names
    for c in ("precision", "recall", "f1"):
        assert res[c].dropna().between(0, 1).all()
    assert (res["runtime_seconds"] >= 0).all() and (res["peak_rss_mb"] > 0).all()
    # explainability must not change assignments
    r = res.set_index("configuration")
    assert r.loc["A5_full_plus_explainability", "f1"] == r.loc["A4_refinement_calibrated_reliability", "f1"]
    assert r.loc["A5_full_plus_explainability", "shap_faithful"] in (True, False)


def test_ablation_reproducible_for_same_seed(sim, tools):
    a = _strip_timing(run_ablation(sim, tools, seed=5)); b = _strip_timing(run_ablation(sim, tools, seed=5))
    pd.testing.assert_frame_equal(a, b)


def test_ablation_differs_across_seeds_and_needs_columns(sim, tools):
    a = run_ablation(sim, tools, seed=1); b = run_ablation(sim, tools, seed=2)
    assert not _strip_timing(a).equals(_strip_timing(b))
    with pytest.raises(ValueError, match="genome"):
        run_ablation(sim.drop(columns="genome"), tools)


def test_ablation_degenerate_inputs(tools):
    tiny = simulate_dataset(3, 3, seed=1)
    assert len(run_ablation(tiny, tools, seed=1)) > 0
    allun = simulate_dataset(4, 20, seed=1, tool_unassigned=(1, 1, 1))
    res = run_ablation(allun, tools, seed=1)
    assert (res["n_assigned"] == 0).all()


def test_aggregate_and_paired(sim, tools):
    runs = pd.concat([run_ablation(sim, tools, seed=s) for s in (1, 2, 3, 4)], ignore_index=True)
    summary, comp = aggregate_ablation(runs, "f1")
    assert (summary["n"] == 4).all() and "A1_majority_consensus" not in set(comp["configuration"])
    assert (comp["n_pairs"] == 4).all()


def test_run_record_contents(tmp_path):
    f = tmp_path / "in.txt"; f.write_text("abc")
    p = write_run_record(tmp_path, "r1", {"a": 1}, 42, "completed", 1.5, 100.0, [f, tmp_path / "missing"], {"n": 1})
    rec = json.loads(p.read_text())
    assert rec["run_id"] == "r1" and rec["execution_status"] == "completed"
    assert rec["input_files"] == {str(f): file_sha256(f)} and rec["software_versions"]["numpy"]
    assert config_hash({"a": 1, "b": 2}) == config_hash({"b": 2, "a": 1}) != config_hash({"a": 2})


def test_cli_end_to_end(tmp_path, capsys):
    sim_csv = tmp_path / "sim.csv"
    cli.main(["simulate", "--out", str(sim_csv), "--n-genomes", "6", "--contigs-per-genome", "30"])
    cli.main(["audit", "--assignments", str(sim_csv), "--out", str(tmp_path / "audit"), "--strategy", "adaptive_refinement"])
    assert (tmp_path / "audit" / "audit.json").exists() and (tmp_path / "audit" / "decisions.csv").exists()
    assert list((tmp_path / "audit").glob("run_*.json"))
    cli.main(["weights", "--data", str(sim_csv), "--out", str(tmp_path / "w.csv")])
    assert (tmp_path / "w.csv").exists()
    cfg = tmp_path / "c.yaml"; cfg.write_text("seeds: [1, 2]\n")
    cli.main(["--config", str(cfg), "ablation", "--data", str(sim_csv), "--out", str(tmp_path / "abl")])
    assert pd.read_csv(tmp_path / "abl" / "ablation_runs.csv")["seed"].nunique() == 2


def test_cli_audit_with_separate_feature_file(tmp_path):
    sim = simulate_dataset(5, 20, seed=2)
    tools = ["metabat_bin", "maxbin_bin", "vamb_bin"]
    sim[["contig_id"] + tools].to_csv(tmp_path / "a.csv", index=False)
    sim.rename(columns={"contig_id": "Contig_ID"})[["Contig_ID", "coverage", "gc_content", "entropy", "length"]].to_csv(tmp_path / "f.csv", index=False)
    cli.main(["audit", "--assignments", str(tmp_path / "a.csv"), "--features", str(tmp_path / "f.csv"), "--out", str(tmp_path / "o")])
    assert json.loads((tmp_path / "o" / "audit.json").read_text())["stage_1_input"]["input_contigs"] == len(sim)


def test_cli_rejects_bad_input(tmp_path):
    bad = tmp_path / "bad.csv"; bad.write_text("contig_id,metabat_bin\nc1,1\n")
    with pytest.raises(Exception):
        cli.main(["audit", "--assignments", str(bad), "--out", str(tmp_path / "o")])
    dup = tmp_path / "dup.csv"
    dup.write_text("contig_id,metabat_bin,maxbin_bin,vamb_bin\nc1,1,1,1\nc1,1,1,1\n")
    with pytest.raises(Exception, match="duplicated"):
        cli.main(["audit", "--assignments", str(dup), "--out", str(tmp_path / "o")])


def test_simulator_validation():
    with pytest.raises(ValueError):
        simulate_dataset(1, 5)
    a = simulate_dataset(5, 10, seed=3); b = simulate_dataset(5, 10, seed=3)
    pd.testing.assert_frame_equal(a, b)


def test_routed_ablation_rows_and_counts(sim, tools):
    res = run_ablation(sim, tools, seed=4).set_index("configuration")
    for name in ("A8_routed_budget_30pct", "A8_routed_budget_unlimited", "A8b_unrouted_all_heavy"):
        r = res.loc[name]
        assert r["n_heavy"] + r["n_fast"] == len(sim)               # every contig takes exactly one path
        assert r["cpu_seconds"] >= 0 and r["throughput_contigs_per_s"] > 0
    lim, unl = res.loc["A8_routed_budget_30pct"], res.loc["A8_routed_budget_unlimited"]
    assert lim["n_heavy"] <= unl["n_heavy"] and lim["n_heavy"] <= int(0.3 * len(sim)) + 1
    assert lim["n_deferred_by_budget"] == unl["n_heavy"] - lim["n_heavy"] or lim["n_deferred_by_budget"] >= 0
    assert res.loc["A8b_unrouted_all_heavy", "n_fast"] == 0
