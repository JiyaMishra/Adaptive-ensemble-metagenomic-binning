"""Command line entry point:  python -m src.cli <command> [options]

simulate   write a synthetic benchmark with ground truth
audit      score + refine + contig-accounting audit on an assignment table
ablation   A0-A6 ablation over several seeds with paired statistics
weights    E1-E5 confidence-weight experiments on labelled data
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from .ensemble.accounting import build_audit, write_audit
from .ensemble.calibration import assign_tiers, quantile_thresholds, group_split, weight_experiments
from .ensemble.confidence import ConfidenceWeights, score_table
from .ensemble.harmonization import harmonize
from .ensemble.refinement import RefinementParams, STRATEGIES, refine
from .evaluation.benchmarking import run_ablation
from .evaluation.metrics import contig_correct
from .evaluation.reporting import aggregate_ablation, write_run_record
from .evaluation.simulate import simulate_dataset
from .resource_manager.routing import ResourceMonitor

DEFAULT_CFG = {
    "tools": ["metabat_bin", "maxbin_bin", "vamb_bin"],
    "tau": 0.5,
    "weights": {"agreement": 0.50, "biological": 0.35, "coverage": 0.15},
    "random_seed": 42,
    "seeds": [42, 43, 44],
}


def load_config(path: str | None) -> dict:
    cfg = dict(DEFAULT_CFG)
    if path:
        with open(path) as f:
            cfg.update(yaml.safe_load(f) or {})
    return cfg


def _weights(cfg) -> ConfidenceWeights:
    w = cfg["weights"]
    return ConfidenceWeights(w["agreement"], w["biological"], w["coverage"])


def cmd_simulate(a, cfg):
    df = simulate_dataset(a.n_genomes, a.contigs_per_genome, seed=a.seed)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.out, index=False)
    print(f"wrote {len(df)} simulated contigs to {a.out}")


def cmd_audit(a, cfg):
    tools = cfg["tools"]
    raw = pd.read_csv(a.assignments, dtype=str if False else None)
    if a.features:
        feats = pd.read_csv(a.features)
        feats = feats.rename(columns={"Contig_ID": "contig_id"})
        raw = raw.merge(feats, on="contig_id", how="left", suffixes=("", "_f"))
    df = harmonize(raw, tools)
    with ResourceMonitor() as mon:
        comp = score_table(df, _weights(cfg), tools, cfg["tau"])
        th = quantile_thresholds(comp["confidence"])
        tiers = assign_tiers(comp["confidence"], th)
        dec = refine(df, comp, tiers, a.strategy, tools, None, RefinementParams(tau=cfg["tau"]))
    audit = build_audit(df, comp, tiers, dec, tools)
    out = Path(a.out)
    write_audit(audit, out)
    comp.assign(tier=tiers).to_csv(out / "confidence_scores.csv", index=False)
    dec.to_csv(out / "decisions.csv", index=False)
    write_run_record(out, a.run_id, cfg, cfg["random_seed"], "completed", mon.runtime_seconds, mon.peak_rss_mb,
                     [a.assignments] + ([a.features] if a.features else []), audit)
    print(f"audit OK: all invariants hold ({len(df)} contigs). outputs in {out}")


def cmd_ablation(a, cfg):
    tools = cfg["tools"]
    data = pd.read_csv(a.data)
    runs = []
    with ResourceMonitor() as mon:
        for s in cfg["seeds"]:
            runs.append(run_ablation(data, tools, seed=s, weights=_weights(cfg), tau=cfg["tau"]))
    res = pd.concat(runs, ignore_index=True)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    res.to_csv(out / "ablation_runs.csv", index=False)
    summary, comp = aggregate_ablation(res, "f1")
    summary.to_csv(out / "ablation_summary_f1.csv", index=False)
    comp.to_csv(out / "ablation_paired_vs_A1_f1.csv", index=False)
    write_run_record(out, a.run_id, cfg, cfg["random_seed"], "completed", mon.runtime_seconds, mon.peak_rss_mb, [a.data])
    print(summary.round(3).to_string(index=False))


def cmd_weights(a, cfg):
    tools = cfg["tools"]
    df = harmonize(pd.read_csv(a.data), tools)
    comp = score_table(df, _weights(cfg), tools, cfg["tau"])
    dec = refine(df, comp, assign_tiers(comp["confidence"], quantile_thresholds(comp["confidence"])), "consensus", tools)
    correct = contig_correct(dec["final_cluster"], df["genome"], df["length"])
    _, va, _ = group_split(df["genome"], seed=cfg["random_seed"])
    ok = correct.iloc[va].notna().to_numpy()
    res = weight_experiments(comp.iloc[va][ok].reset_index(drop=True), correct.iloc[va].to_numpy()[ok].astype(int),
                             seed=cfg["random_seed"])
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    res.to_csv(a.out, index=False)
    print(res.round(4).to_string(index=False))
    print("corr(A, V) on validation:", res.attrs.get("corr_A_V"))


def cmd_reconcile(a, cfg):
    import json
    from .ensemble.legacy import reconcile
    rep = reconcile(a.results_dir, a.feature_matrix)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(rep, indent=2))
    for f in rep["findings"]:
        print("-", f)
    print(f"{len(rep['findings'])} finding(s); full report: {a.out}")


def build_parser():
    p = argparse.ArgumentParser(prog="python -m src.cli")
    p.add_argument("--config", default=None)
    sub = p.add_subparsers(dest="command", required=True)
    s = sub.add_parser("simulate"); s.add_argument("--out", required=True)
    s.add_argument("--n-genomes", type=int, default=12); s.add_argument("--contigs-per-genome", type=int, default=80)
    s.add_argument("--seed", type=int, default=42); s.set_defaults(fn=cmd_simulate)
    s = sub.add_parser("audit"); s.add_argument("--assignments", required=True)
    s.add_argument("--features"); s.add_argument("--out", required=True)
    s.add_argument("--strategy", choices=STRATEGIES, default="confidence_guided")
    s.add_argument("--run-id", default="audit_001"); s.set_defaults(fn=cmd_audit)
    s = sub.add_parser("ablation"); s.add_argument("--data", required=True); s.add_argument("--out", required=True)
    s.add_argument("--run-id", default="ablation_001"); s.set_defaults(fn=cmd_ablation)
    s = sub.add_parser("weights"); s.add_argument("--data", required=True); s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_weights)
    s = sub.add_parser("reconcile"); s.add_argument("--results-dir", required=True)
    s.add_argument("--feature-matrix"); s.add_argument("--out", required=True); s.set_defaults(fn=cmd_reconcile)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    cfg = load_config(args.config)
    np.random.seed(cfg["random_seed"])
    args.fn(args, cfg)


if __name__ == "__main__":
    sys.exit(main())
