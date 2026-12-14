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
from ..resource_manager.routing import ResourceMonitor
from .metrics import assignment_metrics, contig_correct

ABLATIONS = {
    "A1_majority_consensus": "consensus",
    "A2_consensus_plus_confidence": "confidence_guided",
    "A3_confidence_plus_refinement": "adaptive_refinement",
    "A4_refinement_calibrated_reliability": "adaptive_refinement",
    "A5_full_plus_explainability": "adaptive_refinement",
    "A6_full_plus_adaptive_weights": "adaptive_refinement",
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
    res = pd.DataFrame(rows)
    res.attrs["fit_runtime_seconds"] = mon_fit.runtime_seconds
    return res
