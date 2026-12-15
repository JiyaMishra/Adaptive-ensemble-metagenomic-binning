"""Ablation A0-A6 on one dataset with genome-grouped train/val/test splits.

Fitting (reliability, thresholds, weights, SHAP model) uses train/validation
genomes only; every reported metric is computed on held-out test genomes.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np
import pandas as pd

from ..ensemble.adaptation import AdaptationParams, adapt_over_batches
from ..ensemble.calibration import (
    assign_tiers, auroc, expected_calibration_error, group_split,
    quantile_thresholds, supervised_thresholds, tool_reliability,
)
from ..ensemble.confidence import ConfidenceWeights, apply_weights, score_table
from ..ensemble.harmonization import harmonize
from ..ensemble.refinement import RefinementParams, refine
from ..explainability.prediction_model import AssignmentConfidenceModel, build_features
from ..explainability.shap_analysis import faithfulness, shap_values
from ..resource_manager.routing import FAST, HEAVY, ResourceMonitor, route_contigs
from .metrics import assignment_metrics, contig_correct

TUNE_GRID = {"tau": (0.2, 0.35, 0.5), "overlap": ("jaccard", "containment"), "accept_score": (0.1, 0.2, 0.3, 0.4, 0.5)}


def tune_on_validation(df, tools, va_idx, weights, reliability, base_params: RefinementParams, target_precision=0.9):
    """Pick (tau, overlap) for consensus and (tau, overlap, accept_score) for S3 by
    validation-genome F1. Returns (best_consensus_params, best_s3_params, best_th_by_key).
    Only validation rows are scored; test genomes are never touched."""
    from dataclasses import replace
    length, genome = df["length"], df["genome"]
    va = df.iloc[va_idx].reset_index(drop=True)

    def val_f1(labels):
        m = assignment_metrics(labels.iloc[va_idx].reset_index(drop=True), va["genome"], va["length"])
        return m["f1"] if np.isfinite(m["f1"]) else -1.0

    best_c, best_s = (-2, None), (-2, None)
    for tau in TUNE_GRID["tau"]:
        for ov in TUNE_GRID["overlap"]:
            comp = score_table(df, weights, tools, tau, ov)
            p0 = replace(base_params, tau=tau, overlap=ov)
            cons = refine(df, comp, ["MEDIUM"] * len(df), "consensus", tools, None, p0)
            f = val_f1(cons["final_cluster"])
            if f > best_c[0]:
                best_c = (f, p0)
            ok = contig_correct(cons["final_cluster"], genome, length)
            vok = ok.iloc[va_idx].notna().to_numpy()
            yv = ok.iloc[va_idx].to_numpy()[vok]
            sc = comp["confidence"].iloc[va_idx].to_numpy()[vok]
            th = supervised_thresholds(sc, yv, target_precision) if len(yv) and len(np.unique(yv)) > 1 \
                else quantile_thresholds(comp["confidence"])
            tiers = assign_tiers(comp["confidence"], th)
            for acc in TUNE_GRID["accept_score"]:
                p1 = replace(p0, accept_score=acc)
                f = val_f1(refine(df, comp, tiers, "adaptive_refinement", tools, reliability, p1)["final_cluster"])
                if f > best_s[0]:
                    best_s = (f, p1)
    return best_c[1], best_s[1]


ABLATIONS = {
    "A1_majority_consensus": "consensus",
    "A2_consensus_plus_confidence": "confidence_guided",
    "A3_confidence_plus_refinement": "adaptive_refinement",
    "A4_refinement_calibrated_reliability": "adaptive_refinement",
    "A5_full_plus_explainability": "adaptive_refinement",
    "A6_full_plus_adaptive_weights": "adaptive_refinement",
    "A1b_consensus_tuned_on_validation": "consensus",
    "A7_refinement_tuned_on_validation": "adaptive_refinement",
    "A8_routed_budget_30pct": "adaptive_refinement",
    "A8_routed_budget_unlimited": "adaptive_refinement",
    "A8b_unrouted_all_heavy": "adaptive_refinement",
}


def run_ablation(
    data: pd.DataFrame,
    tools: Sequence[str],
    seed: int = 42,
    weights: ConfidenceWeights = ConfidenceWeights(),
    tau: float = 0.5,
    params: RefinementParams = RefinementParams(),
    target_precision: float = 0.9,
    with_shap: bool = True,
) -> pd.DataFrame:
    """One row per configuration with test-genome metrics, runtime and memory."""
    df = harmonize(data, tools)
    if "genome" not in df.columns or "length" not in df.columns:
        raise ValueError("benchmark data needs 'genome' and 'length' columns")
    tr, va, te = group_split(df["genome"], seed=seed)
    length = df["length"]
    rows = []

    def record(name, labels, mon, extra=None):
        m = assignment_metrics(labels.iloc[te].reset_index(drop=True), df["genome"].iloc[te].reset_index(drop=True),
                               length.iloc[te].reset_index(drop=True))
        rows.append({"configuration": name, "seed": seed, **m, **mon.as_dict(), **(extra or {})})

    # A0: individual binners
    for t in tools:
        with ResourceMonitor() as mon:
            labels = df[t]
        record(f"A0_{t}", labels, mon)

    # scores & validation-only fitting
    with ResourceMonitor() as mon_fit:
        comp = score_table(df, weights, tools, tau)
        val_correct_by_tool = {t: contig_correct(df[t].iloc[va], df["genome"].iloc[va], length.iloc[va]).dropna()
                               for t in tools}
        reliability = tool_reliability(df, val_correct_by_tool)
        base = refine(df, comp, assign_tiers(comp["confidence"], quantile_thresholds(comp["confidence"])),
                      "consensus", tools, None, params)
        base_correct = contig_correct(base["final_cluster"], df["genome"], length)
        v_ok = base_correct.iloc[va].notna().to_numpy()
        yv = base_correct.iloc[va].to_numpy()[v_ok]
        sv_scores = comp["confidence"].iloc[va].to_numpy()[v_ok]
        th_sup = supervised_thresholds(sv_scores, yv, target_precision) if len(yv) and len(np.unique(yv)) > 1 \
            else quantile_thresholds(comp["confidence"])
    th_unsup = quantile_thresholds(comp["confidence"])

    def run(name, strategy, rel, comp_df, th):
        with ResourceMonitor() as mon:
            mon.n_items = len(df)
            tiers = assign_tiers(comp_df["confidence"], th)
            out = refine(df, comp_df, tiers, strategy, tools, rel, params)
        return out, mon

    out, mon = run("A1", "consensus", None, comp, th_unsup)
    record("A1_majority_consensus", out["final_cluster"], mon)
    out, mon = run("A2", "confidence_guided", None, comp, th_sup)
    record("A2_consensus_plus_confidence", out["final_cluster"], mon)
    out, mon = run("A3", "adaptive_refinement", None, comp, th_sup)
    record("A3_confidence_plus_refinement", out["final_cluster"], mon)
    out, mon = run("A4", "adaptive_refinement", reliability, comp, th_sup)
    record("A4_refinement_calibrated_reliability", out["final_cluster"], mon)

    # A5: same assignments as A4 + explanation model (explainability never changes
    # assignments; we report model quality and explanation faithfulness instead).
    extra = {}
    ok_tr = base_correct.iloc[tr].notna().to_numpy()
    if with_shap and ok_tr.sum() > 0 and base_correct.iloc[te].notna().any():
        X = build_features(comp, df)
        mdl = AssignmentConfidenceModel(seed=seed).fit(X.iloc[tr][ok_tr], base_correct.iloc[tr].to_numpy()[ok_tr].astype(int))
        ok_te = base_correct.iloc[te].notna().to_numpy()
        Xte = X.iloc[te][ok_te]
        yte = base_correct.iloc[te].to_numpy()[ok_te].astype(int)
        p = mdl.predict_proba(Xte)
        sample = Xte.iloc[: min(len(Xte), 300)]
        sv = shap_values(mdl, sample)
        extra = {"model_auroc": auroc(p, yte), "model_ece": expected_calibration_error(p, yte),
                 "confidence_auroc": auroc(comp["confidence"].iloc[te].to_numpy()[ok_te], yte),
                 **{f"shap_{k}": v for k, v in faithfulness(mdl, sample, sv, seed=seed).items()}}
    record("A5_full_plus_explainability", out["final_cluster"], mon, extra)

    # A6: adaptive weights learned on validation batches only, then applied everywhere
    components = comp.iloc[va].reset_index(drop=True)
    yb = contig_correct(base["final_cluster"].iloc[va].reset_index(drop=True),
                        df["genome"].iloc[va].reset_index(drop=True), length.iloc[va].reset_index(drop=True))
    yb = yb.fillna(0).to_numpy()
    w_adapt, hist = adapt_over_batches(weights, components, yb, AdaptationParams(batch_size=max(50, len(components) // 4)))
    comp6 = apply_weights(comp, w_adapt)
    out6, mon6 = run("A6", "adaptive_refinement", reliability, comp6, th_sup)
    record("A6_full_plus_adaptive_weights", out6["final_cluster"], mon6,
           {"w_agreement": w_adapt.agreement, "w_biological": w_adapt.biological, "w_coverage": w_adapt.coverage})
    # A1b / A7: hyper-parameters (tau, overlap measure, accept score) tuned on VALIDATION genomes
    with ResourceMonitor() as mon7:
        p_cons, p_s3 = tune_on_validation(df, tools, va, weights, reliability, params)
        comp_c = score_table(df, weights, tools, p_cons.tau, p_cons.overlap)
        outc = refine(df, comp_c, ["MEDIUM"] * len(df), "consensus", tools, None, p_cons)
        comp_s = score_table(df, weights, tools, p_s3.tau, p_s3.overlap)
        okc = contig_correct(outc["final_cluster"], df["genome"], length)
        vok = okc.iloc[va].notna().to_numpy()
        th_s = supervised_thresholds(comp_s["confidence"].iloc[va].to_numpy()[vok], okc.iloc[va].to_numpy()[vok], target_precision) \
            if vok.any() and len(np.unique(okc.iloc[va].to_numpy()[vok])) > 1 else quantile_thresholds(comp_s["confidence"])
        out7 = refine(df, comp_s, assign_tiers(comp_s["confidence"], th_s), "adaptive_refinement", tools, reliability, p_s3)
    record("A1b_consensus_tuned_on_validation", outc["final_cluster"], mon7,
           {"tuned_tau": p_cons.tau, "tuned_overlap": p_cons.overlap})
    record("A7_refinement_tuned_on_validation", out7["final_cluster"], mon7,
           {"tuned_tau": p_s3.tau, "tuned_overlap": p_s3.overlap, "tuned_accept_score": p_s3.accept_score})
    # A8: resource-aware routing. HIGH contigs take FAST_PATH (weighted vote, no refinement); the rest take
    # HEAVY_ENSEMBLE until a memory budget (here: enough for `route_fraction` of all contigs) is used up,
    # overflow is deferred to FAST_PATH and counted. A8b: the same S3 with EVERY contig sent down the heavy path.
    heavy_cost = 0.05
    for name, frac in (("A8_routed_budget_30pct", 0.3), ("A8_routed_budget_unlimited", None)):
        with ResourceMonitor() as monr:
            monr.n_items = len(df)
            tiers = assign_tiers(comp["confidence"], th_sup)
            budget = (frac * len(df) * heavy_cost) if frac else 1e9
            routes = route_contigs(tiers, budget, heavy_cost)
            routed_tiers = np.where(routes["route"].to_numpy() == HEAVY, tiers, "HIGH")  # FAST_PATH = protected vote
            outr = refine(df, comp, routed_tiers, "adaptive_refinement", tools, reliability, params)
        record(name, outr["final_cluster"], monr,
               {"n_heavy": int((routes["route"] == HEAVY).sum()), "n_fast": int((routes["route"] == FAST).sum()),
                "n_deferred_by_budget": int(routes["deferred_by_budget"].sum())})
    with ResourceMonitor() as monu:
        monu.n_items = len(df)
        outu = refine(df, comp, ["MEDIUM"] * len(df), "adaptive_refinement", tools, reliability, params)
    record("A8b_unrouted_all_heavy", outu["final_cluster"], monu, {"n_heavy": len(df), "n_fast": 0, "n_deferred_by_budget": 0})
    res = pd.DataFrame(rows)
    res.attrs["fit_runtime_seconds"] = mon_fit.runtime_seconds
    return res


def weight_experiment_for_dataset(data: pd.DataFrame, tools: Sequence[str], seed: int = 42,
                                  weights: ConfidenceWeights = ConfidenceWeights(), tau: float = 0.5) -> pd.DataFrame:
    """E1-E5 on the VALIDATION genomes of one dataset (consensus correctness as the label)."""
    from ..ensemble.calibration import weight_experiments
    df = harmonize(data, tools)
    comp = score_table(df, weights, tools, tau)
    base = refine(df, comp, ["MEDIUM"] * len(df), "consensus", tools, None, RefinementParams(tau=tau))
    correct = contig_correct(base["final_cluster"], df["genome"], df["length"])
    _, va, _ = group_split(df["genome"], seed=seed)
    ok = correct.iloc[va].notna().to_numpy()
    res = weight_experiments(comp.iloc[va][ok].reset_index(drop=True), correct.iloc[va].to_numpy()[ok].astype(int), seed=seed)
    res["corr_A_V"] = res.attrs.get("corr_A_V")
    return res
