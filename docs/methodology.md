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

The code implements and tests the roadmap. **No claim that the method beats DAS Tool /
metaWRAP / Binette has been established**: those baselines are not yet run, and the only
benchmark executed so far is the synthetic generator (`evaluation/simulate.py`), where S3
trades recall for precision and does *not* beat plain majority consensus on F1. Real
benchmarking (CAMI, mock communities, ERR13958310) is the next step.
