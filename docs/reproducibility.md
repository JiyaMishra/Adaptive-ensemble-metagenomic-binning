# Reproducibility

```bash
pip install -r requirements.txt            # or: conda env create -f environment.yml
pytest -q                                  # 100+ tests
snakemake -s workflow/Snakefile --cores 2  # simulate -> audit -> weights -> ablation (demo)
python -m src.cli simulate --out data/simulated/x.csv
python -m src.cli audit    --assignments data/simulated/x.csv --out results/ensemble/x
python -m src.cli weights  --data data/simulated/x.csv --out results/ensemble/x/weights.csv
python -m src.cli --config configs/ablation.yaml ablation --data data/simulated/x.csv --out results/ablation/x
docker build -t adaptive-binning . && docker run --rm adaptive-binning
```

Every run writes `run_<id>.json`: config + hash, seed, package versions, SHA-256 of input files,
runtime and peak memory measured during the run, and the audit counts. Nothing in it is typed by hand.
Intermediate tables (`confidence_scores.csv`, `decisions.csv`) are kept so each contig's fate is traceable.

Seeds: all randomness (data simulation, splits, Random Forest, bootstrap) takes an explicit seed;
repeated runs with the same seed are tested to give identical metrics.

To audit real binner output, give `cli audit` a table `contig_id, metabat_bin, maxbin_bin, vamb_bin`
(`framework/results/ensemble_dataframe.csv` already has this shape) plus `--features` for the feature matrix.
Pin exact binner versions in `environment.yml` and record them with the run.

## Real data

```bash
git lfs install && git lfs pull                       # data/assemblies/ERR13958310_1500/final.contigs.fa is an LFS file
python scripts/make_provenance.py                     # data/PROVENANCE.md + data/checksums.sha256 (verifies the LFS oid)
python scripts/check_env.py                           # tells you exactly what is missing
bash scripts/run_tests.sh                             # tests + a record in results/test_runs/
snakemake -s workflow/Snakefile --configfile configs/real_ERR13958310.yaml --cores 2 real_all
python -m src.cli reconcile --results-dir framework/results --feature-matrix data/processed/ERR13958310_1500/featurematrix.csv --out results/reconcile.json
```

`reconcile` cross-checks legacy result files (row counts, dataset mix-ups, the two selectors, a "selected" tool that never assigned).
Run records now include external tool versions (`metabat2`, `maxbin2`, `vamb`, `checkm2`, `gunc`, `drep`, ... or null if absent).
Per-seed records for the simulated benchmark are in `results/benchmarks/runs/`.
`docker/Dockerfile.full` installs the binners and quality tools; it has not been built here (no Docker daemon in the authoring workspace).
No LICENSE file is included on purpose: the project has a patent filing, so choose the licence (and timing of any open release) yourself.

## Real quality scores (CheckM2 / GUNC / Binette) - run on a machine with internet

The authoring sandbox cannot reach the CheckM2/GUNC database hosts, so these were not run there. On your Mac/Linux box:
```bash
git lfs pull
mamba create -n q -c conda-forge -c bioconda checkm2 gunc binette dastool && conda activate q
checkm2 database --download --path ./db_checkm2 && gunc download_db ./db_gunc
bash scripts/run_quality.sh 4        # writes results/real/ERR13958310/quality_summary.csv (HQ/MQ counts, contamination, GUNC pass rate)
```
`quality_summary.csv` compares the three raw binners, Binette, and the S1/S2/S3 strategies. Use it to (a) confirm or reject the
0.50/0.35/0.15 weights: rerun `scripts/run_quality.sh` with `--weights` presets from `configs/` and keep the weights with the best HQ+MQ at
equal contamination, and (b) fill in the real-data ablation. Until this file exists, no claim of biological improvement on real data is supported.

## Licence and Docker
No LICENSE is bundled (patent filing: choose it yourself, e.g. keep all rights until grant, or Apache-2.0 which has a patent clause).
`docker/Dockerfile.full` is untested: `docker build -f docker/Dockerfile.full -t aembin .` (works with your Colima setup).
