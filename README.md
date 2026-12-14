# Adaptive ensemble metagenomic binning

Confidence-aware, contig-level ensemble of MetaBAT2 / MaxBin2 / VAMB.

* `framework/` — original implementation (frozen; branch `baseline_original`).
* `src/` — journal-development implementation: agreement, confidence, calibration, three refinement
  strategies, stage-by-stage accounting, SHAP on a defined model, bounded weight adaptation,
  resource routing, evaluation metrics, paired statistics, A0–A6 ablation. See `docs/`.
* `tests/` — pytest suite. `workflow/Snakefile`, `Dockerfile`, `environment.yml`, `configs/`.

```bash
pip install -r requirements.txt && pytest -q
snakemake -s workflow/Snakefile --cores 2
```

Status: implemented and tested on synthetic data; **not yet benchmarked against DAS Tool / metaWRAP / Binette
on real or CAMI data** — see `docs/methodology.md` ("Honest status").
