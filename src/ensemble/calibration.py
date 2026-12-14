"""Threshold calibration, weight experiments and reliability estimation.

Rules enforced here:
* thresholds / weights are fitted on training or validation data only;
* splits are grouped by reference genome so related contigs never leak
  between train and test;
* every procedure is deterministic given a seed.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Mapping, Sequence

import numpy as np
import pandas as pd

from .confidence import ConfidenceWeights, PRESETS, apply_weights


@dataclass(frozen=True)
class Thresholds:
    low: float
    high: float
    method: str

    def __post_init__(self):
        if not (np.isfinite(self.low) and np.isfinite(self.high)) or self.low > self.high:
            raise ValueError("need finite low <= high")

    def to_dict(self):
        return asdict(self)


def quantile_thresholds(scores, low_q: float = 0.25, high_q: float = 0.75) -> Thresholds:
    """Unsupervised: tiers by score quantiles. No labels needed."""
    s = np.asarray(scores, dtype=float)
    s = s[np.isfinite(s)]
    if s.size == 0:
        raise ValueError("no finite scores to calibrate on")
    if not 0 <= low_q <= high_q <= 1:
        raise ValueError("need 0 <= low_q <= high_q <= 1")
    lo, hi = np.quantile(s, [low_q, high_q])
    return Thresholds(float(lo), float(hi), f"quantile({low_q},{high_q})")


def supervised_thresholds(
    scores, correct, target_precision: float = 0.95
) -> Thresholds:
    """Labelled-validation thresholds (``correct`` is 0/1 from ground truth).

    HIGH = the lowest score such that assignments scoring at-or-above it still
    reach ``target_precision``. LOW = the highest score such that the contigs
    scoring at-or-below it are mostly wrong (cumulative precision < 0.5).
    Fit on validation data only.
    """
    s = np.asarray(scores, dtype=float)
    y = np.asarray(correct, dtype=float)
    ok = np.isfinite(s) & np.isfinite(y)
    s, y = s[ok], y[ok]
    if s.size == 0:
        raise ValueError("no usable validation scores")
    order = np.argsort(-s, kind="stable")
    s_sorted, y_sorted = s[order], y[order]
    cum_prec = np.cumsum(y_sorted) / np.arange(1, len(y_sorted) + 1)
    meets = np.where(cum_prec >= target_precision)[0]
    high = float(s_sorted[meets.max()]) if meets.size else float(s_sorted[0])
    # LOW: scan upward from the bottom while the tail precision stays < 0.5
    asc = np.argsort(s, kind="stable")
    tail_prec = np.cumsum(y[asc]) / np.arange(1, len(asc) + 1)
    below = np.where(tail_prec < 0.5)[0]
    low = float(s[asc][below.max()]) if below.size else float(s.min())
    low = min(low, high)
    return Thresholds(low, high, f"supervised(target_precision={target_precision})")


def assign_tiers(scores, th: Thresholds) -> np.ndarray:
    """HIGH if score >= high, LOW if score < low, otherwise MEDIUM.

    When low == high (degenerate score distribution) everything is MEDIUM
    rather than inventing a split.
    """
    s = np.asarray(scores, dtype=float)
    tiers = np.full(s.shape, "MEDIUM", dtype=object)
    if th.low == th.high:
        return tiers
    tiers[s >= th.high] = "HIGH"
    tiers[s < th.low] = "LOW"
    return tiers


def expected_calibration_error(prob, correct, n_bins: int = 10) -> float:
    """ECE of predicted correctness probability vs observed correctness."""
    p = np.asarray(prob, dtype=float)
    y = np.asarray(correct, dtype=float)
    ok = np.isfinite(p) & np.isfinite(y)
    p, y = p[ok], y[ok]
    if p.size == 0:
        return float("nan")
    bins = np.minimum((p * n_bins).astype(int), n_bins - 1)
    ece = 0.0
    for b in range(n_bins):
        m = bins == b
        if m.any():
            ece += m.mean() * abs(p[m].mean() - y[m].mean())
    return float(ece)


def auroc(scores, correct) -> float:
    """Rank-based AUROC (ties handled by average rank); NaN if one class only."""
    s = np.asarray(scores, dtype=float)
    y = np.asarray(correct, dtype=int)
    n1, n0 = int(y.sum()), int((1 - y).sum())
    if n1 == 0 or n0 == 0:
        return float("nan")
    ranks = pd.Series(s).rank(method="average").to_numpy()
    return float((ranks[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def group_split(groups: Sequence, fractions=(0.5, 0.25, 0.25), seed: int = 42):
    """Split row indices into train/val/test by group (e.g. reference genome).

    Whole groups go to one side, so no genome appears in two splits. Returns
    three index arrays. Needs at least 3 groups.
    """
    g = pd.Series(list(groups)).astype(str)
    uniq = np.array(sorted(g.unique()))
    if len(uniq) < 3:
        raise ValueError("need at least 3 groups for a train/val/test split")
    if abs(sum(fractions) - 1) > 1e-9:
        raise ValueError("fractions must sum to 1")
    rng = np.random.default_rng(seed)
    rng.shuffle(uniq)
    n_tr = max(1, int(round(fractions[0] * len(uniq))))
    n_va = max(1, int(round(fractions[1] * len(uniq))))
    n_tr = min(n_tr, len(uniq) - 2)
    n_va = min(n_va, len(uniq) - n_tr - 1)
    sets = (set(uniq[:n_tr]), set(uniq[n_tr : n_tr + n_va]), set(uniq[n_tr + n_va :]))
    return tuple(np.where(g.isin(s).to_numpy())[0] for s in sets)


def weight_experiments(
    components: pd.DataFrame, correct, include_learned: bool = True, seed: int = 42
) -> pd.DataFrame:
    """Compare E1-E4 fixed weights (and E5 learned) by AUROC of confidence vs
    assignment correctness. ``components`` needs A, B, V, n_assigned columns and
    must be validation data. Also reports corr(A, V) to flag double counting.
    """
    y = np.asarray(correct, dtype=int)
    mask = (components["n_assigned"] > 0).to_numpy()
    rows = []
    presets: dict[str, ConfidenceWeights] = dict(PRESETS)
    if include_learned and mask.sum() >= 10 and len(np.unique(y[mask])) == 2:
        from sklearn.linear_model import LogisticRegression

        X = components.loc[mask, ["A", "B", "V"]].to_numpy()
        clf = LogisticRegression(max_iter=1000, random_state=seed).fit(X, y[mask])
        coef = np.clip(clf.coef_[0], 0, None)
        if coef.sum() > 0:
            presets["E5_learned"] = ConfidenceWeights.from_array(coef)
    for name, w in presets.items():
        conf = apply_weights(components, w)["confidence"].to_numpy()
        rows.append(
            {
                "experiment": name,
                "w_agreement": w.agreement,
                "w_biological": w.biological,
                "w_coverage": w.coverage,
                "auroc": auroc(conf[mask], y[mask]),
                "ece": expected_calibration_error(conf[mask], y[mask]),
            }
        )
    out = pd.DataFrame(rows)
    corr = components.loc[mask, ["A", "V"]].corr().iloc[0, 1] if mask.sum() > 2 else np.nan
    out.attrs["corr_A_V"] = float(corr) if np.isfinite(corr) else None
    return out


def tool_reliability(
    assign: pd.DataFrame, correct_by_tool: Mapping[str, pd.Series], prior_strength: float = 10.0
) -> dict[str, float]:
    """Per-tool reliability = smoothed precision of its assignments on validation
    data: (correct + prior*0.5) / (assigned + prior). The 0.5 prior stops a tool
    with a handful of assignments from reaching 0 or 1.
    """
    out = {}
    for tool, ok in correct_by_tool.items():
        ok = pd.Series(ok).dropna()
        out[tool] = float((ok.sum() + 0.5 * prior_strength) / (len(ok) + prior_strength))
    return out
