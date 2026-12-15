# Benchmark report (SIMULATED data, ground truth known)

10 independent replicates per scenario (new dataset + new genome split each). Metrics are on held-out test genomes; tuning used validation genomes only. Cells are mean over replicates. **Simulated data only — not evidence for real-data claims.**

## f1

| configuration                        |   easy |   medium |   hard |   one_weak_tool |
|:-------------------------------------|-------:|---------:|-------:|----------------:|
| A0_metabat_bin                       |  0.969 |    0.908 |  0.755 |           0.937 |
| A0_maxbin_bin                        |  0.948 |    0.83  |  0.657 |           0.939 |
| A0_vamb_bin                          |  0.957 |    0.869 |  0.732 |           0.594 |
| A1_majority_consensus                |  0.997 |    0.939 |  0.806 |           0.961 |
| A1b_consensus_tuned_on_validation    |  0.997 |    0.969 |  0.809 |           0.973 |
| A2_consensus_plus_confidence         |  0.997 |    0.921 |  0.725 |           0.961 |
| A3_confidence_plus_refinement        |  0.985 |    0.625 |  0.504 |           0.861 |
| A4_refinement_calibrated_reliability |  0.985 |    0.628 |  0.518 |           0.861 |
| A6_full_plus_adaptive_weights        |  0.985 |    0.624 |  0.378 |           0.861 |
| A7_refinement_tuned_on_validation    |  0.986 |    0.911 |  0.73  |           0.951 |

## precision

| configuration                        |   easy |   medium |   hard |   one_weak_tool |
|:-------------------------------------|-------:|---------:|-------:|----------------:|
| A0_metabat_bin                       |  0.983 |    0.931 |  0.799 |           0.963 |
| A0_maxbin_bin                        |  0.974 |    0.886 |  0.746 |           0.965 |
| A0_vamb_bin                          |  0.976 |    0.909 |  0.789 |           0.608 |
| A1_majority_consensus                |  0.997 |    0.94  |  0.807 |           0.961 |
| A1b_consensus_tuned_on_validation    |  0.997 |    0.969 |  0.81  |           0.973 |
| A2_consensus_plus_confidence         |  0.997 |    0.95  |  0.876 |           0.961 |
| A3_confidence_plus_refinement        |  0.999 |    0.996 |  0.939 |           1     |
| A4_refinement_calibrated_reliability |  0.999 |    0.996 |  0.942 |           1     |
| A6_full_plus_adaptive_weights        |  0.999 |    0.999 |  0.951 |           1     |
| A7_refinement_tuned_on_validation    |  0.999 |    0.991 |  0.891 |           0.995 |

## recall

| configuration                        |   easy |   medium |   hard |   one_weak_tool |
|:-------------------------------------|-------:|---------:|-------:|----------------:|
| A0_metabat_bin                       |  0.955 |    0.886 |  0.716 |           0.912 |
| A0_maxbin_bin                        |  0.924 |    0.781 |  0.588 |           0.914 |
| A0_vamb_bin                          |  0.938 |    0.833 |  0.683 |           0.58  |
| A1_majority_consensus                |  0.997 |    0.939 |  0.805 |           0.961 |
| A1b_consensus_tuned_on_validation    |  0.997 |    0.969 |  0.809 |           0.973 |
| A2_consensus_plus_confidence         |  0.997 |    0.903 |  0.643 |           0.961 |
| A3_confidence_plus_refinement        |  0.971 |    0.489 |  0.263 |           0.756 |
| A4_refinement_calibrated_reliability |  0.971 |    0.492 |  0.274 |           0.756 |
| A6_full_plus_adaptive_weights        |  0.971 |    0.485 |  0.178 |           0.756 |
| A7_refinement_tuned_on_validation    |  0.974 |    0.852 |  0.628 |           0.912 |

## HQ_MAGs

| configuration                        |   easy |   medium |   hard |   one_weak_tool |
|:-------------------------------------|-------:|---------:|-------:|----------------:|
| A0_metabat_bin                       |    2.1 |      0.3 |    0   |             0.8 |
| A0_maxbin_bin                        |    1   |      0   |    0   |             1.5 |
| A0_vamb_bin                          |    1.3 |      0   |    0   |             0   |
| A1_majority_consensus                |    3   |      0.7 |    0   |             2.9 |
| A1b_consensus_tuned_on_validation    |    3   |      3.7 |    0.2 |             3.9 |
| A2_consensus_plus_confidence         |    3   |      0.6 |    0   |             2.9 |
| A3_confidence_plus_refinement        |    2.8 |      0   |    0   |             0   |
| A4_refinement_calibrated_reliability |    2.8 |      0   |    0   |             0   |
| A6_full_plus_adaptive_weights        |    2.8 |      0   |    0   |             0   |
| A7_refinement_tuned_on_validation    |    2.9 |      1.7 |    0.2 |             2.9 |

## F1 difference vs A1 majority consensus (paired by replicate; Wilcoxon p in brackets)

| configuration                        | easy           | medium         | hard           | one_weak_tool   |
|:-------------------------------------|:---------------|:---------------|:---------------|:----------------|
| A0_maxbin_bin                        | -0.049 (0.002) | -0.109 (0.002) | -0.149 (0.002) | -0.022 (0.01)   |
| A0_vamb_bin                          | -0.04 (0.002)  | -0.07 (0.002)  | -0.074 (0.014) | -0.368 (0.002)  |
| A1_majority_consensus                | nan            | nan            | nan            | nan             |
| A1b_consensus_tuned_on_validation    | nan            | 0.03 (0.002)   | 0.003 (0.375)  | 0.012 (0.002)   |
| A2_consensus_plus_confidence         | nan            | -0.018 (0.5)   | -0.082 (0.016) | nan             |
| A3_confidence_plus_refinement        | -0.012 (0.002) | -0.314 (0.004) | -0.284 (0.016) | -0.101 (0.002)  |
| A4_refinement_calibrated_reliability | -0.012 (0.002) | -0.312 (0.004) | -0.269 (0.016) | -0.101 (0.002)  |
| A6_full_plus_adaptive_weights        | -0.012 (0.002) | -0.315 (0.004) | -0.41 (0.016)  | -0.101 (0.002)  |
| A7_refinement_tuned_on_validation    | -0.011 (0.002) | -0.028 (0.625) | -0.076 (0.049) | -0.01 (0.027)   |

## Parameters chosen on validation (A7)

| scenario      | tuned_tau                 | tuned_accept_score   |
|:--------------|:--------------------------|:---------------------|
| easy          | {0.2: 10}                 | {0.1: 10}            |
| hard          | {0.2: 5, 0.35: 4, 0.5: 1} | {0.1: 10}            |
| medium        | {0.2: 7, 0.35: 2, 0.5: 1} | {0.1: 10}            |
| one_weak_tool | {0.2: 10}                 | {0.1: 10}            |

## Mean runtime (s) and process peak RSS (MB)

| configuration                        |   runtime_seconds |   peak_rss_mb |
|:-------------------------------------|------------------:|--------------:|
| A0_metabat_bin                       |              0    |        231.85 |
| A0_maxbin_bin                        |              0    |        231.89 |
| A0_vamb_bin                          |              0    |        231.89 |
| A1_majority_consensus                |              0.04 |        231.91 |
| A1b_consensus_tuned_on_validation    |             24.52 |        232.13 |
| A2_consensus_plus_confidence         |              0.04 |        231.91 |
| A3_confidence_plus_refinement        |              0.51 |        231.91 |
| A4_refinement_calibrated_reliability |              0.5  |        231.92 |
| A6_full_plus_adaptive_weights        |              0.52 |        232.04 |
| A7_refinement_tuned_on_validation    |             24.52 |        232.13 |

## Assignment-confidence model and SHAP faithfulness

| scenario      |   model_auroc |   confidence_auroc |   model_ece |   shap_faithful |
|:--------------|--------------:|-------------------:|------------:|----------------:|
| easy          |         0.974 |              0.989 |       0.009 |               1 |
| hard          |         0.717 |              0.733 |       0.098 |               1 |
| medium        |         0.833 |              0.84  |       0.131 |               1 |
| one_weak_tool |         0.957 |              0.918 |       0.035 |               1 |

## Confidence-weight experiments E1-E5 (validation genomes; mean AUROC / ECE of confidence vs consensus correctness)

E1 = original 0.50/0.35/0.15. Higher AUROC and lower ECE are better.

| experiment         |   ('auroc', 'easy') |   ('auroc', 'hard') |   ('auroc', 'medium') |   ('auroc', 'one_weak_tool') |   ('ece', 'easy') |   ('ece', 'hard') |   ('ece', 'medium') |   ('ece', 'one_weak_tool') |
|:-------------------|--------------------:|--------------------:|----------------------:|-----------------------------:|------------------:|------------------:|--------------------:|---------------------------:|
| E1_original        |               0.992 |               0.767 |                 0.873 |                        0.927 |             0.277 |             0.265 |               0.342 |                      0.402 |
| E2_equal           |               0.989 |               0.669 |                 0.831 |                        0.891 |             0.219 |             0.148 |               0.237 |                      0.287 |
| E3_agreement_heavy |               0.99  |               0.774 |                 0.879 |                        0.931 |             0.298 |             0.378 |               0.434 |                      0.496 |
| E4_biology_heavy   |               0.979 |               0.703 |                 0.814 |                        0.867 |             0.276 |             0.13  |               0.238 |                      0.294 |
| E5_learned         |               0.99  |               0.781 |                 0.883 |                        0.944 |             0.274 |             0.331 |               0.419 |                      0.536 |

Mean corr(A, V) (double-counting check): {'easy': 0.06, 'hard': -0.378, 'medium': -0.04, 'one_weak_tool': -0.052}

## Routed (FAST_PATH / HEAVY_ENSEMBLE) vs unrouted

|                                                 |      f1 |   recall |   precision |   runtime_seconds |   cpu_seconds |   throughput_contigs_per_s |   peak_rss_mb |   n_heavy |   n_fast |   n_deferred_by_budget |
|:------------------------------------------------|--------:|---------:|------------:|------------------:|--------------:|---------------------------:|--------------:|----------:|---------:|-----------------------:|
| ('easy', 'A8_routed_budget_30pct')              |   0.995 |    0.991 |       0.998 |             0.782 |         0.778 |                   1161.46  |       227.953 |     268.9 |    629.4 |                  629.4 |
| ('easy', 'A8_routed_budget_unlimited')          |   0.985 |    0.971 |       0.999 |             0.141 |         0.14  |                   6374.49  |       227.953 |     898.3 |      0   |                    0   |
| ('easy', 'A8b_unrouted_all_heavy')              |   0.985 |    0.971 |       0.999 |             0.145 |         0.143 |                   6283.34  |       227.953 |     898.3 |      0   |                    0   |
| ('hard', 'A8_routed_budget_30pct')              |   0.741 |    0.656 |       0.851 |             1.313 |         1.307 |                    982.683 |       234.32  |     378.4 |    884.4 |                  540.6 |
| ('hard', 'A8_routed_budget_unlimited')          |   0.518 |    0.274 |       0.942 |             1.153 |         1.146 |                   2209.68  |       234.32  |     919   |    343.8 |                    0   |
| ('hard', 'A8b_unrouted_all_heavy')              | nan     |    0     |     nan     |             0.237 |         0.237 |                   5633.03  |       234.32  |    1262.8 |      0   |                    0   |
| ('medium', 'A8_routed_budget_30pct')            |   0.884 |    0.818 |       0.964 |             1.06  |         1.051 |                   1226.94  |       231.433 |     339.4 |    865   |                  617.4 |
| ('medium', 'A8_routed_budget_unlimited')        |   0.628 |    0.492 |       0.996 |             0.494 |         0.491 |                   4679.18  |       231.433 |     956.8 |    247.6 |                    0   |
| ('medium', 'A8b_unrouted_all_heavy')            |   0.516 |    0.36  |       1     |             0.193 |         0.192 |                   6251.89  |       231.433 |    1204.4 |      0   |                    0   |
| ('one_weak_tool', 'A8_routed_budget_30pct')     |   0.953 |    0.932 |       0.974 |             0.989 |         0.986 |                   1229.12  |       234.845 |     360.9 |    843.5 |                  843.5 |
| ('one_weak_tool', 'A8_routed_budget_unlimited') |   0.861 |    0.756 |       1     |             0.2   |         0.199 |                   6066.41  |       234.845 |    1204.4 |      0   |                    0   |
| ('one_weak_tool', 'A8b_unrouted_all_heavy')     |   0.861 |    0.756 |       1     |             0.192 |         0.191 |                   6298.97  |       234.845 |    1204.4 |      0   |                    0   |
