# Reconciliation of the legacy `framework/results` (author's local checkout, 2026-12-15)

Checked directly on the author's checkout (`Desktop/Adaptive-ensemble-metagenomic-binning`, commit c3e8555). All files are for the
configured ERR13958310_1500 dataset (19,482 contigs):

| file | rows | non-null |
|---|---|---|
| metabat2/metabat_assignments.csv | 19,482 | 19,482 |
| maxbin2/maxbin_assignments.csv | 18,973 | 18,973 |
| vamb/vamb_assignments.csv | 13,237 | 13,237 |
| confidence_scores.csv, execution_routes.csv | 19,482 | - |
| ensemble/final_bins.csv | 19,482 | 13,560 `final_bin` |
| explanations/humanized_explanations.csv | 19,482 | 19,482 `selected_bin` |

These per-tool counts equal the ones from the independent rerun in `docs/real_data_run.md` (19,482 / 18,973 / 13,237).

Findings
1. **The audit's 494-row `ensemble_dataframe.csv` / 191-0-203 tables / 311 `adaptive_decisions.csv` are not in this checkout.**
   `ensemble_dataframe.csv` and `adaptive_decisions.csv` do not exist here. Those files belong to a different working copy (a `metagem_1500` run);
   they cannot be reconciled against this one. Delete or regenerate them in that copy; the new `build_ensemble_dataframe` refuses such mixes.
2. **Selector bug confirmed on real output.** `ensemble/final_bins.csv` selected VAMB for 16,033 contigs although VAMB assigned only 13,237;
   5,902 of those (and 20 MaxBin2 picks) have no bin, which is why only 13,560 of 19,482 rows have a `final_bin`.
   `humanized_explanations.csv` comes from a second selector and shows a bin for every contig, so the two outputs disagree by design.
   `select_final` (this repo) fixes the first; the second should be retired or generated from the same decision table.
3. Zero MaxBin2 rows is not true of this checkout (18,973 rows).

Not possible from here: CheckM2/GUNC (their reference databases are on hosts blocked in both the cloud workspace and the
author's machine), and the local assembly FASTA is deleted in the working tree (needs `git lfs pull`).
