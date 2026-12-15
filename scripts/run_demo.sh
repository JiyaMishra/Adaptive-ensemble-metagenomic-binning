#!/usr/bin/env bash
# Runs every feature on the bundled demo metagenome (data/demo) in about a minute on a laptop.
#   bash scripts/run_demo.sh            ->  results/demo/
set -euo pipefail
export PYTHONPATH=.
D=data/demo; R=results/demo; mkdir -p $R
[ -f $D/assignments.csv ] || python scripts/make_demo_dataset.py
python - <<'PY'
import pandas as pd
pd.read_csv("data/demo/assignments.csv").merge(pd.read_csv("data/demo/ground_truth.csv"), on="contig_id").to_csv("results/demo/with_truth.csv", index=False)
PY
for S in consensus confidence_guided adaptive_refinement; do      # agreement, confidence, tiers, 3 strategies, accounting, run record
  python -m src.cli audit --assignments $D/assignments.csv --out $R/$S --strategy $S --run-id demo_$S
done
python -m src.cli weights  --data $R/with_truth.csv --out $R/weights      # weight experiments E1-E5
python -m src.cli ablation --data $R/with_truth.csv --out $R/ablation     # A0-A8 incl. SHAP, adaptive weights, routing, paired stats, resources
echo "done: see $R/ (ablation/*.csv, */audit.md, run_*.json)"
