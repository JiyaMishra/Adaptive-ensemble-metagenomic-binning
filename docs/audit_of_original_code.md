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
