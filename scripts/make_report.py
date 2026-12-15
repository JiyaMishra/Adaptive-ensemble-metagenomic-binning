"""Build results/benchmarks/REPORT.md from the saved CSVs."""
import pandas as pd

ORDER = ["A0_metabat_bin", "A0_maxbin_bin", "A0_vamb_bin", "A1_majority_consensus", "A1b_consensus_tuned_on_validation",
         "A2_consensus_plus_confidence", "A3_confidence_plus_refinement", "A4_refinement_calibrated_reliability",
         "A6_full_plus_adaptive_weights", "A7_refinement_tuned_on_validation"]
SC = ["easy", "medium", "hard", "one_weak_tool"]
s = pd.read_csv("results/benchmarks/summary.csv"); c = pd.read_csv("results/benchmarks/paired_vs_A1.csv")
r = pd.read_csv("results/benchmarks/all_runs.csv")
out = ["# Benchmark report (SIMULATED data, ground truth known)", "",
       f"{r.seed.nunique()} independent replicates per scenario (new dataset + new genome split each). "
       "Metrics are on held-out test genomes; tuning used validation genomes only. "
       "Cells are mean over replicates. **Simulated data only — not evidence for real-data claims.**", ""]
for m in ("f1", "precision", "recall", "HQ_MAGs"):
    t = s[s.metric == m].pivot(index="configuration", columns="scenario", values="mean").reindex(ORDER)[SC].round(3)
    out += [f"## {m}", "", t.to_markdown(), ""]
x = c[c.metric == "f1"]
d = x.pivot(index="configuration", columns="scenario", values="mean_diff").reindex(ORDER[1:])[SC].round(3)
p = x.pivot(index="configuration", columns="scenario", values="wilcoxon_p").reindex(ORDER[1:])[SC].round(3)
out += ["## F1 difference vs A1 majority consensus (paired by replicate; Wilcoxon p in brackets)", "",
        (d.astype(str) + " (" + p.astype(str) + ")").to_markdown(), ""]
a7 = r[r.configuration == "A7_refinement_tuned_on_validation"]
out += ["## Parameters chosen on validation (A7)", "",
        a7.groupby("scenario")[["tuned_tau", "tuned_accept_score"]].agg(lambda v: v.value_counts().to_dict()).to_markdown(), ""]
res = r.groupby("configuration")[["runtime_seconds", "peak_rss_mb"]].mean().round(2).reindex(ORDER)
out += ["## Mean runtime (s) and process peak RSS (MB)", "", res.to_markdown(), ""]
f = r[r.configuration == "A5_full_plus_explainability"].groupby("scenario")[["model_auroc", "confidence_auroc", "model_ece", "shap_faithful"]].mean().round(3)
out += ["## Assignment-confidence model and SHAP faithfulness", "", f.to_markdown(), ""]
w = pd.read_csv("results/benchmarks/weight_experiments.csv")
wt = w.groupby(["scenario", "experiment"])[["auroc", "ece"]].mean().round(3).unstack("scenario")
out += ["## Confidence-weight experiments E1-E5 (validation genomes; mean AUROC / ECE of confidence vs consensus correctness)", "",
        "E1 = original 0.50/0.35/0.15. Higher AUROC and lower ECE are better.", "", wt.to_markdown(), "",
        f"Mean corr(A, V) (double-counting check): {w.groupby('scenario')['corr_A_V'].mean().round(3).to_dict()}", ""]
routed = r[r.configuration.str.startswith("A8")].groupby(["scenario", "configuration"])[
    ["f1", "recall", "precision", "runtime_seconds", "cpu_seconds", "throughput_contigs_per_s", "peak_rss_mb", "n_heavy", "n_fast", "n_deferred_by_budget"]].mean().round(3)
out += ["## Routed (FAST_PATH / HEAVY_ENSEMBLE) vs unrouted", "", routed.to_markdown(), ""]
open("results/benchmarks/REPORT.md", "w").write("\n".join(out))
