# Observations on the original implementation (`framework/`, branch `baseline_original`)

From reading the code only; the binner outputs and result files behind the patent report's
counts are not in the repository, so the numeric discrepancies (180 vs 14,507 LOW; 4,871 vs 331 HIGH;
14,053 MaxBin2 vs 5,429 MetaBAT2; 572 bins before/after) **could not be reproduced here**.

1. `confidence_guided_refinement.py` picks the tool with the highest adaptive weight
   (`max(scores, key=...)`) and takes that tool's bin without checking that the tool assigned
   the contig, so `final_bin` can be empty; ties silently favour MetaBAT2 (dict order). The
   selection is driven by weights, not by the stated MetaBAT2 → MaxBin2 → VAMB priority, so the
   per-tool counts need not follow that priority.
2. `confidence_engine.py` thresholds: HIGH = `q3 + max(-skew,0)·IQR`, LOW = `q1 − max(skew,0)·IQR`.
   With positive skew the LOW cut falls *below* q1 (few LOW contigs); with negative skew HIGH is above q3.
   Tier counts therefore depend on skewness, not a fixed rule. Hypothesis, to verify with the real scores:
   this may contribute to count mismatches against other stages that use different tier definitions.
3. `biological_consistency` filters the whole dataframe per row per tool (O(N · bins)); the new
   vectorised version scores 19,482 contigs in ~0.1 s.
4. Agreement was Jaccard over full bins (kept), but a one-tool contig used a hard-coded 0.35 (kept as an explicit parameter).
5. Root `requirements.txt` was empty (now pinned); no tests, no CI, no run records.
6. `evaluation/{metrics,benchmark,compare_models}.py` and `explainability/feature_importance.py` are empty files.

New code lives in `src/` and does not modify `framework/`.

## Added after running the original pipeline on the real assembly (2026-12-15)

* **The 19,482-contig assembly is a Git LFS file.** A plain clone contains a 134-byte pointer; `git lfs pull`
  fetches the real 105,725,955-byte FASTA (SHA-256 matches the pointer; 19,482 contigs, 1,500-502,181 bp).
  Its depth table and feature matrix also have 19,482 rows, so the configured ERR13958310 inputs are mutually consistent.
  The 494-contig `metagem_1500` set is a different dataset; legacy result files built from it (494 rows) do not belong
  to the configured ERR13958310 run. `ensemble_utils.build_ensemble_dataframe` now refuses to mix them.
* **Silent empty binner.** `run_metabat2.py` wrote an *empty* assignment file when MetaBAT2 segfaulted and carried on.
  It now raises. (A zero-row binner in a "three-binner" ensemble is the failure the audit saw for MaxBin2.)
* **Two parallel selectors.** `adaptive_decision.py` (consensus on raw bin IDs) and
  `confidence_guided_refinement.py` (highest adaptive weight) both write per-contig assignments and are not reconciled,
  which is the likely reason for the 311 vs 193 mismatch. Verify with `python -m src.cli reconcile` on the files.
* **Bin IDs compared across tools.** `adaptive_decision.py` counts "support" by exact equality of bin labels from different
  tools ("bin 3" of MetaBAT2 vs "bin 3" of MaxBin2). Those labels are unrelated; use overlap (`src/ensemble/agreement.py`).
* **Wrapper parameters.** `run_metabat2.py` passes `-s 1500` (minimum *bin* size 1.5 kb, i.e. one contig). On the real data
  this yields 2,091 MetaBAT2 bins of which 1,667 are single contigs (default is 200 kb). VAMB with one sample's coverage
  yields 11,931 clusters, 11,896 of them single contigs.
* **4,871 is a quartile by construction.** With quantile tiers the HIGH tier is the top 25% of 19,482 = 4,871 contigs,
  independent of quality. The patent report's 4,871 protected contigs matches this count; HIGH/LOW counts from
  quantile-style cuts say nothing about correctness. (Consistent with, not proof of, how the patent count arose.)
