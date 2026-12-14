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
| A0_metabat_bin                       |              0    |        228.83 |
| A0_maxbin_bin                        |              0    |        228.88 |
| A0_vamb_bin                          |              0    |        228.88 |
| A1_majority_consensus                |              0.04 |        228.92 |
| A1b_consensus_tuned_on_validation    |             27.2  |        229.12 |
| A2_consensus_plus_confidence         |              0.04 |        228.92 |
| A3_confidence_plus_refinement        |              0.53 |        228.92 |
| A4_refinement_calibrated_reliability |              0.56 |        228.92 |
| A6_full_plus_adaptive_weights        |              0.59 |        229.02 |
| A7_refinement_tuned_on_validation    |             27.2  |        229.12 |

## Assignment-confidence model and SHAP faithfulness

| scenario      |   model_auroc |   confidence_auroc |   model_ece |   shap_faithful |
|:--------------|--------------:|-------------------:|------------:|----------------:|
| easy          |         0.974 |              0.989 |       0.009 |               1 |
| hard          |         0.716 |              0.733 |       0.098 |               1 |
| medium        |         0.835 |              0.84  |       0.131 |               1 |
| one_weak_tool |         0.957 |              0.918 |       0.035 |               1 |
