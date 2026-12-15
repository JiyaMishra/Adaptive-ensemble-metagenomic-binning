# Methodology (journal_development)

Research question: *can a confidence-aware, contig-level ensemble improve the quality and
reliability of metagenomic binning versus individual binners and established refiners,
at acceptable computational cost?* Everything here exists to answer that question.

## Components (all in `src/`, all unit-tested)

| Component | Module | Definition |
|---|---|---|
| Harmonization | `ensemble/harmonization.py` | one validated row per contig; unassigned tokens (`-1`, `NA`, empty ...) → NaN; duplicate/unknown contigs rejected |
| Agreement A(c) | `ensemble/agreement.py` | mean Jaccard overlap of the bins containing c, over tool pairs that both assigned c. Bin *names* are never compared |
| Biological consistency B(c) | `ensemble/confidence.py` | per tool, per feature (coverage, GC, entropy, log10 length): `exp(-0.5·|x − median| / (1.4826·MAD))` against c's bin, averaged over features then tools. Bins with < 3 members give no evidence |
| Coverage V(c) | `ensemble/confidence.py` | (#tools assigning c) / (#tools) |
| Confidence | `ensemble/confidence.py` | `wA·A + wB·B + wV·V`, weights non-negative and sum to 1. One-tool contigs use `A = single_tool_agreement` (0.35, a stated prior); unassigned → 0 |
| Thresholds | `ensemble/calibration.py` | unsupervised quantiles, or supervised (HIGH = lowest score keeping precision ≥ target on **validation** genomes). Degenerate scores → all MEDIUM |
| Weights | `ensemble/calibration.py` | E1 original 0.50/0.35/0.15, E2 equal, E3 agreement-heavy, E4 biology-heavy, E5 learned (logistic regression, validation only); AUROC + ECE; corr(A,V) reported to flag double counting |
| Strategies | `ensemble/refinement.py` | S1 majority consensus · S2 S1 minus LOW · S3 HIGH protected, MEDIUM/LOW re-decided by reliability-weighted votes + biological fit to the cluster's HIGH-tier profile |
| Reliability | `ensemble/calibration.py` | per-tool smoothed precision on validation genomes |
| Accounting | `ensemble/accounting.py` | counts per stage + invariants that raise on any lost/duplicated/forced contig |
| Assignment-confidence model | `explainability/prediction_model.py` | Random Forest, P(consensus assignment correct) from ground truth (training genomes only) |
| SHAP | `explainability/shap_analysis.py` | TreeExplainer on that model + deletion-test faithfulness |
| Adaptation | `ensemble/adaptation.py` | bounded weight updates from component/correctness correlation; evaluated as A6 |
| Routing / resources | `resource_manager/routing.py` | FAST_PATH vs HEAVY_ENSEMBLE under a memory budget; measured runtime and peak memory |
| Metrics | `evaluation/metrics.py` | precision/recall/F1 (count and bp), ARI, NMI, reference completeness/contamination, HQ/MQ counts, genome recovery |
| Statistics | `evaluation/statistics.py` | mean/SD/95% CI, paired bootstrap CI, Wilcoxon, Cohen's d_z |

## Design rules

* **Never force an assignment.** An unassigned contig beats a wrong one. The accounting
  invariants fail if more contigs are assigned than any tool offered.
* **No leakage.** Splits are by reference genome (`group_split`); weights, thresholds,
  reliability and the SHAP model are fitted on train/validation genomes; metrics are reported
  on held-out test genomes.
* **Unit of replication is the sample/seed, not the contig.** Use ≥ 6 seeds or datasets; with
  5 pairs a Wilcoxon test cannot go below p = 0.0625.
* **SHAP explains the confidence model only.** It is not claimed to improve accuracy.
  Faithfulness is tested separately.
* **Reference completeness here is base-pair based on ground truth.** For real data use
  CheckM2/GUNC (rules in `workflow/Snakefile`), and do not call the former "CheckM2 completeness".

## Ablation

A0 individual binners · A1 majority consensus · A2 + confidence scoring · A3 + selective
refinement · A4 + calibrated reliability · A5 + explainability model (assignments identical
to A4 by construction) · A6 + adaptive weights.

## Honest status

Implemented and tested (113 tests). Benchmarked **only on simulated data** (`scripts/run_benchmark_suite.py`,
4 scenarios × 10 replicates, full tables in `results/benchmarks/REPORT.md`). What those runs show:

* Consensus of the three binners beats every single binner in every scenario (paired Wilcoxon, p ≤ 0.014).
* **Tuning the overlap threshold/measure on validation genomes (A1b) is the best method tested**: F1 +0.030
  (medium, p = 0.002) and +0.012 (one weak tool, p = 0.002) over plain majority consensus, and 3.7 vs 0.7
  high-quality MAGs in the medium scenario; no gain in hard (p = 0.375).
* Confidence-guided refinement (S3) gives the highest *precision* (0.99+ medium) but loses recall, so F1 is
  lower than consensus (−0.01 to −0.31). Even tuned (A7) it does not beat consensus on F1. Validation always
  picked the lowest accept score tried (0.1), i.e. the gating is not helping F1 here.
* Bounded adaptive weights (A6) did not help and hurt in the hard scenario (−0.41 vs A1). Per the roadmap's own
  rule, drop it from the main contribution unless real data show otherwise.
* The SHAP explanations passed the deletion faithfulness test in every run; the confidence model's AUROC is
  similar to the raw confidence score, so it adds explanation, not accuracy.

Not done: DAS Tool / metaWRAP / Binette baselines, CAMI / mock-community / ERR13958310 benchmarks, CheckM2/GUNC
scoring. They need datasets and tools that cannot be downloaded from this workspace; `workflow/Snakefile`
has the CheckM2/GUNC rules ready.

## Findings on routing, adaptive weights and thresholds (simulated benchmark, 10 seeds, F1 mean)

| configuration | easy | medium | hard | one_weak_tool |
|---|---|---|---|---|
| A1 majority consensus | 0.997 | 0.939 | 0.806 | 0.961 |
| A1b consensus tuned on validation | 0.997 | 0.969 | 0.809 | 0.973 |
| A7 refinement tuned | 0.986 | 0.911 | 0.730 | 0.951 |
| A8 routed, 30% heavy budget | 0.995 | 0.884 | 0.741 | 0.953 |
| A8 routed, unlimited | 0.985 | 0.628 | 0.518 | 0.861 |
| A8b all contigs heavy | 0.985 | 0.516 | n/a | 0.861 |

* **Routing does not improve quality; it saves compute.** The 30%-budget run beats "all heavy" only because FAST_PATH contigs keep their
  consensus vote, so fewer contigs are exposed to S3's drop-heavy refinement. The more contigs routed to FAST_PATH, the closer the result
  moves to plain consensus (A1), which is still higher. Report routing as a resource trade-off, not a quality gain.
* **Adaptive weights (A6) are experimental.** They hurt in the hard scenario (F1 0.378 vs 0.806); they are off by default and must not be presented as an improvement.
* **Thresholds:** `src.ensemble.legacy.legacy_thresholds` reproduces the original skew-IQR rule exactly (`tests/test_threshold_unification.py`,
  24 cases against the original function). The quantile and supervised rules are the new methods; the legacy rule is kept as the reference.
* **Selectors:** the legacy pipeline now prints a selector-consistency report after Step 8 so `final_bins.csv` and the adaptive decisions cannot silently disagree.
