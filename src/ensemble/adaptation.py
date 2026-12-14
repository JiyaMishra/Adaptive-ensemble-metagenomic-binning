"""Bounded closed-loop weight adaptation (optional; validate before using).

Feedback signal: on a labelled batch, the correlation between each component
(A, B, V) and assignment correctness. Update per batch:

    w <- clip(w + lr * (target - w), w_min, w_max), renormalised to sum 1

where ``target`` is the signal normalised to sum 1. Bounds, learning rate and
batch size are explicit so the effect is auditable. Whether adaptation helps
must be shown by comparing no-adaptation / fixed / adaptive on held-out data
(see evaluation.benchmarking); it is not assumed.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from .confidence import ConfidenceWeights


@dataclass(frozen=True)
class AdaptationParams:
    learning_rate: float = 0.1
    w_min: float = 0.05
    w_max: float = 0.80
    batch_size: int = 500

    def __post_init__(self):
        if not 0 < self.learning_rate <= 1:
            raise ValueError("learning_rate must be in (0, 1]")
        if not 0 <= self.w_min < self.w_max <= 1:
            raise ValueError("need 0 <= w_min < w_max <= 1")
        if 3 * self.w_min > 1 or 3 * self.w_max < 1:
            raise ValueError("bounds make weights summing to 1 impossible")
        if self.batch_size < 2:
            raise ValueError("batch_size must be >= 2")


def update_weights(w: ConfidenceWeights, components: pd.DataFrame, correct, p: AdaptationParams) -> ConfidenceWeights:
    """One update step. A batch with a single class or constant component leaves
    that component's signal at 0 (no information), never NaN."""
    y = np.asarray(correct, dtype=float)
    mask = (components["n_assigned"] > 0).to_numpy()
    if mask.sum() < 2 or np.unique(y[mask]).size < 2:
        return w
    sig = []
    for col in ("A", "B", "V"):
        x = components.loc[mask, col].to_numpy(dtype=float)
        if np.std(x) < 1e-12:
            sig.append(0.0)
        else:
            c = np.corrcoef(x, y[mask])[0, 1]
            sig.append(max(float(c), 0.0) if np.isfinite(c) else 0.0)
    sig = np.array(sig)
    if sig.sum() <= 0:
        return w
    target = sig / sig.sum()
    new = _project(w.as_array() + p.learning_rate * (target - w.as_array()), p.w_min, p.w_max)
    return ConfidenceWeights.from_array(new)


def _project(x: np.ndarray, lo: float, hi: float) -> np.ndarray:
    """Shift x by a constant and clip to [lo, hi] so that it sums to exactly 1
    (bisection; the sum is monotone in the shift)."""
    a, b = lo - x.max() - 1.0, hi - x.min() + 1.0
    for _ in range(100):
        mid = (a + b) / 2
        if np.clip(x + mid, lo, hi).sum() < 1.0:
            a = mid
        else:
            b = mid
    return np.clip(x + (a + b) / 2, lo, hi)


def adapt_over_batches(w0: ConfidenceWeights, components: pd.DataFrame, correct, p: AdaptationParams = AdaptationParams()):
    """Apply updates batch by batch; returns (final weights, history DataFrame)."""
    y = np.asarray(correct, dtype=float)
    hist = [{"batch": 0, **w0.__dict__}]
    w = w0
    for b, start in enumerate(range(0, len(components), p.batch_size), start=1):
        sl = slice(start, start + p.batch_size)
        w = update_weights(w, components.iloc[sl], y[sl], p)
        hist.append({"batch": b, **w.__dict__})
    return w, pd.DataFrame(hist)
