# Real-data run: ERR13958310 (19,482 contigs >= 1,500 bp)

Binners were run on this checkout's real assembly with the commands in `framework/src/binners/run_*.py`
(MetaBAT2 2:2.18 and MaxBin2 2.2.7 from bioconda, VAMB 5.0.4 + torch 2.6.0 CPU; 2 cores).
Run record with hashes, versions and runtimes: `results/real/ERR13958310/run_binners_real_run.json`
(MetaBAT2 85 s, MaxBin2 208 s, VAMB 248 s wall time).

| tool | contigs assigned | bins | single-contig bins | bins >= 10 contigs |
|---|---|---|---|---|
| MetaBAT2 (`-s 1500`) | 19,482 | 2,091 | 1,667 | 66 |
| MaxBin2 | 18,973 | 39 | 0 | 39 |
| VAMB (default, 1 sample) | 13,237 | 11,931 | 11,896 | 22 |

With a common minimum bin size of 200 kb applied to every tool (`--min-bin-bp 200000`): MetaBAT2 15,933 contigs / 40 bins,
MaxBin2 18,973 / 39, VAMB 1,257 / 19.

Audit (`results/real/ERR13958310/*/audit.md`, all accounting invariants hold on every run):

| | agreement (unanimous / majority / disagreement / single / none) | tiers H / M / L (quantile) | final assigned | retained / reassigned / dropped |
|---|---|---|---|---|
| raw bins, S1 consensus | 1,326 / 3,836 / 14,104 / 216 / 0 | 4,871 / 9,740 / 4,871 | 19,482 | 19,482 / 0 / 0 |
| raw bins, S2 | same | same | 14,611 | 14,611 / 0 / 4,871 |
| raw bins, S3 | same | same | 6,263 | 6,185 / 78 / 13,219 |
| min 200 kb, S1 | 4,147 / 503 / 11,188 / 3,444 / 200 | same | 19,282 | 19,282 / 0 / 0 |
| min 200 kb, S2 | same | same | 14,611 | 14,611 / 0 / 4,671 |
| min 200 kb, S3 | same | same | 5,419 | 5,382 / 37 / 13,863 |

How to read it: there is **no ground truth** here, so these counts show how the pipeline behaves, not whether the bins are right.
CheckM2 / GUNC could not be run in this workspace (their reference database is hosted on a blocked domain).
Most contigs fall in "disagreement" because the three tools cut the genome space very differently; S3 is very
conservative (it leaves ~70% unassigned). Treat S1/S2 with a common minimum bin size as the practical baseline until the
bins are scored with CheckM2/GUNC.

Reproduce: `git lfs pull`, run the three wrappers (or `snakemake -s workflow/Snakefile --configfile configs/real_ERR13958310.yaml real_all`),
`python scripts/build_assignments.py ...`, `python -m src.cli --config configs/real_ERR13958310.yaml audit ...`.
