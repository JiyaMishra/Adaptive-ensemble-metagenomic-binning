# Adaptive ensemble metagenomic binning

Confidence-aware, contig-level ensemble of MetaBAT2, MaxBin2 and VAMB. Each contig gets an agreement score (bin overlap across tools),
a biological-consistency score (coverage, GC, entropy, length vs. its bin) and a coverage score, combined as
`C = 0.50*A + 0.35*B + 0.15*V` (defaults, see "Evidence status"). Contigs are tiered HIGH / MEDIUM / LOW, refined by one of three
strategies (S1 consensus, S2 confidence-guided, S3 adaptive refinement; contigs can stay unassigned), and every contig is
accounted for exactly once at every stage.

## Layout
* `framework/` original implementation (legacy; its selector bug is fixed, see `docs/audit_of_original_code.md`).
* `src/` current implementation: `ensemble/`, `explainability/` (SHAP on a defined Random Forest), `resource_manager/` (FAST_PATH / HEAVY_ENSEMBLE routing),
  `evaluation/` (metrics, paired statistics, A0-A8 ablations), `binning/` (parsers for real binner output), `cli.py`.
* `workflow/Snakefile`, `configs/`, `Dockerfile`, `docker/Dockerfile.full` (untested), `environment.yml`, `requirements.txt`.
* `data/PROVENANCE.md`, `data/checksums.sha256` (the 19,482-contig assembly is a Git LFS file: run `git lfs pull`).
* `results/benchmarks/` simulated benchmark, `results/real/` real-assembly run, `docs/` methods and audits.

## Quick start
```bash
pip install -r requirements.txt
python scripts/check_env.py && bash scripts/run_tests.sh      # 126 tests, record in results/test_runs/
python -m src.cli simulate --help                              # simulated benchmark
snakemake -s workflow/Snakefile --cores 2                      # simulation demo
snakemake -s workflow/Snakefile --configfile configs/real_ERR13958310.yaml --cores 2 real_all   # real data (needs the binners)
python -m src.cli reconcile --results-dir framework/results --feature-matrix data/processed/ERR13958310_1500/featurematrix.csv --out results/reconcile.json
bash scripts/run_quality.sh 4                                  # CheckM2 + GUNC + Binette scoring (needs databases, internet)
```

## Evidence status (read before citing)
* Simulated data: consensus beats single binners; validation-tuned consensus is best; S3 is precise but low-recall; adaptive weights can hurt (`results/benchmarks/REPORT.md`).
* Real assembly ERR13958310: all three binners ran, accounting holds, but there is no ground truth and **no CheckM2/GUNC result yet**, so no claim of biological improvement is supported. The 0.50/0.35/0.15 weights are defaults, not validated on real data.
* Not done: DAS Tool, metaWRAP comparisons; real-data ablation (both need quality scores).

## Licence and citation
No licence is bundled yet (the method is the subject of a patent filing; the owner must choose). Citation metadata: `CITATION.cff` (publication details to be added).
