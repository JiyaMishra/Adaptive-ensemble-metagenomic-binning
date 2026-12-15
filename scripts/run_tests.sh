#!/usr/bin/env bash
# Run the suite and keep a record: results/test_runs/<timestamp>.txt (+ junit xml).
set -e
cd "$(dirname "$0")/.."
python scripts/check_env.py
mkdir -p results/test_runs
ts=$(date -u +%Y%m%dT%H%M%SZ)
python -m pytest -q --junitxml="results/test_runs/$ts.xml" | tee "results/test_runs/$ts.txt"
