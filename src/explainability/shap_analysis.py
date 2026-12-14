"""SHAP attribution for AssignmentConfidenceModel + faithfulness check.

SHAP explains the model's prediction; it does not by itself show that changing
a pipeline weight improves accuracy. ``faithfulness`` tests whether the
features SHAP ranks highest actually move the prediction when removed.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .prediction_model import AssignmentConfidenceModel

try:  # shap is optional at import time so the core pipeline still runs without it
    import shap  # type: ignore
except Exception:  # pragma: no cover
    shap = None


def shap_values(model: AssignmentConfidenceModel, X: pd.DataFrame) -> pd.DataFrame:
    """Per-contig SHAP values for P(correct). Falls back to zeros for a constant
    model (nothing to explain). Raises if shap is unavailable for a real model."""
    if model.model is None:
        return pd.DataFrame(0.0, index=X.index, columns=X.columns)
    if shap is None:
        raise ImportError("the 'shap' package is required (pip install shap)")
    explainer = shap.TreeExplainer(model.model)
    sv = explainer.shap_values(X.to_numpy())
    if isinstance(sv, list):  # older shap: list per class
        sv = sv[1]
    sv = np.asarray(sv)
    if sv.ndim == 3:  # newer shap: (n, features, classes)
        sv = sv[:, :, 1]
    return pd.DataFrame(sv, index=X.index, columns=X.columns)


def explain_contig(sv_row: pd.Series, x_row: pd.Series, top: int = 3) -> str:
    """Plain-English reason for one contig's predicted reliability."""
    order = sv_row.abs().sort_values(ascending=False).index[:top]
    parts = []
    for f in order:
        direction = "raised" if sv_row[f] > 0 else "lowered"
        parts.append(f"{f} ({x_row[f]:.3g}) {direction} confidence by {abs(sv_row[f]):.3f}")
    return "; ".join(parts) if parts else "no informative features"


def faithfulness(model: AssignmentConfidenceModel, X: pd.DataFrame, sv: pd.DataFrame, k: int = 2, seed: int = 42) -> dict:
    """Deletion test. Replace each contig's top-k |SHAP| features by the column
    mean and measure the mean absolute prediction change; compare with k random
    features. Faithful explanations => top-k change > random-k change."""
    if len(X) == 0 or model.model is None:
        return {"top_k_change": float("nan"), "random_k_change": float("nan"), "faithful": None}
    k = max(1, min(k, X.shape[1]))
    base = model.predict_proba(X)
    means = X.mean().to_numpy()
    Xa = X.to_numpy()
    top_idx = np.argsort(-np.abs(sv.to_numpy()), axis=1)[:, :k]
    rng = np.random.default_rng(seed)
    rnd_idx = np.vstack([rng.choice(X.shape[1], size=k, replace=False) for _ in range(len(X))])

    def change(idx):
        Xm = Xa.copy()
        for j in range(k):
            Xm[np.arange(len(Xm)), idx[:, j]] = means[idx[:, j]]
        return float(np.mean(np.abs(base - model.predict_proba(pd.DataFrame(Xm, columns=X.columns)))))

    t, r = change(top_idx), change(rnd_idx)
    return {"top_k_change": t, "random_k_change": r, "faithful": bool(t > r)}
