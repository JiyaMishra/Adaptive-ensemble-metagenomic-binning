"""Multi-scenario, multi-seed benchmark on SIMULATED data (ground truth known).

python scripts/run_benchmark_suite.py --out results/benchmarks --seeds 12
Each seed regenerates the dataset (independent replicate) and the genome split.
"""
import argparse
from pathlib import Path

import pandas as pd

from src.evaluation.benchmarking import run_ablation, weight_experiment_for_dataset
from src.evaluation.reporting import write_run_record
from src.evaluation.reporting import aggregate_ablation
from src.evaluation.simulate import TOOLS, simulate_dataset

SCENARIOS = {
    "easy":   dict(n_genomes=15, contigs_per_genome=60, tool_accuracy=(0.95, 0.92, 0.94), tool_unassigned=(0.03, 0.05, 0.04)),
    "medium": dict(n_genomes=20, contigs_per_genome=60, tool_accuracy=(0.88, 0.80, 0.84), tool_unassigned=(0.05, 0.12, 0.08),
                   split_prob=0.15, merge_prob=0.08),
    "hard":   dict(n_genomes=25, contigs_per_genome=50, tool_accuracy=(0.75, 0.65, 0.70), tool_unassigned=(0.10, 0.20, 0.15),
                   split_prob=0.3, merge_prob=0.2, feature_noise=2.0),
    "one_weak_tool": dict(n_genomes=20, contigs_per_genome=60, tool_accuracy=(0.92, 0.92, 0.45), tool_unassigned=(0.05, 0.05, 0.05)),
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/benchmarks")
    ap.add_argument("--seeds", type=int, default=12)
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    allruns, summaries, comps, wexp = [], [], [], []
    for name, kw in SCENARIOS.items():
        runs = []
        for seed in range(100, 100 + a.seeds):
            data = simulate_dataset(seed=seed, **kw)
            r = run_ablation(data, TOOLS, seed=seed)
            r.insert(0, "scenario", name)
            runs.append(r)
            w = weight_experiment_for_dataset(data, TOOLS, seed=seed)
            w.insert(0, "seed", seed); w.insert(0, "scenario", name); wexp.append(w)
            write_run_record(out / "runs", f"{name}_seed{seed}", {"scenario": name, **{k: str(v) for k, v in kw.items()}},
                             seed, "completed", float(r["runtime_seconds"].sum()), float(r["peak_rss_mb"].max()),
                             [], {"configurations": r.set_index("configuration")[["precision", "recall", "f1", "HQ_MAGs",
                                  "runtime_seconds", "cpu_seconds", "peak_rss_mb"]].round(6).to_dict("index")})
        runs = pd.concat(runs, ignore_index=True)
        allruns.append(runs)
        for metric in ("f1", "precision", "recall", "HQ_MAGs"):
            s, c = aggregate_ablation(runs, metric)
            s.insert(0, "scenario", name); c.insert(0, "scenario", name)
            summaries.append(s); comps.append(c)
        print("done", name, flush=True)
    pd.concat(allruns).to_csv(out / "all_runs.csv", index=False)
    pd.concat(summaries).to_csv(out / "summary.csv", index=False)
    pd.concat(comps).to_csv(out / "paired_vs_A1.csv", index=False)
    pd.concat(wexp).to_csv(out / "weight_experiments.csv", index=False)


if __name__ == "__main__":
    main()
