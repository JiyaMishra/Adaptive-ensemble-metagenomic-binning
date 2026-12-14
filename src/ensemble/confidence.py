"""Contig-level confidence C(c) = wA*A(c) + wB*B(c) + wV*V(c).

A(c)  agreement between binners (see agreement.py), in [0, 1].
B(c)  biological consistency of the contig with the profile of the bin(s)
      that contain it, in [0, 1]. Computed per candidate bin, relative to the
      other members of that bin, using robust (median/MAD) statistics.
V(c)  assignment coverage = (#tools that assigned c) / (#tools), in [0, 1].

When only one tool assigned c there is no pair to compare, so A(c) is replaced
by ``single_tool_agreement`` (a documented prior, default 0.35 as in the
original implementation). When no tool assigned c, C(c) = 0.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np
import pandas as pd

from .agreement import agreement_table
from .harmonization import DEFAULT_TOOLS

BIO_FEATURES = ("coverage", "gc_content", "entropy", "length")
LOG_FEATURES = {"length"}
MIN_BIN_SIZE = 3


@dataclass(frozen=True)
class ConfidenceWeights:
    agreement: float = 0.50
    biological: float = 0.35
    coverage: float = 0.15

    def __post_init__(self):
        vals = (self.agreement, self.biological, self.coverage)
        if any((not np.isfinite(v)) or v < 0 for v in vals):
            raise ValueError("weights must be finite and non-negative")
        if abs(sum(vals) - 1.0) > 1e-6:
            raise ValueError(f"weights must sum to 1 (got {sum(vals):.6f})")

    def as_array(self) -> np.ndarray:
        return np.array([self.agreement, self.biological, self.coverage])

    @classmethod
    def from_array(cls, a) -> "ConfidenceWeights":
        a = np.clip(np.asarray(a, dtype=float), 0, None)
        if a.sum() <= 0:
            raise ValueError("cannot normalise all-zero weights")
        a = a / a.sum()
        return cls(float(a[0]), float(a[1]), float(a[2]))


PRESETS = {
    "E1_original": ConfidenceWeights(0.50, 0.35, 0.15),
    "E2_equal": ConfidenceWeights(1 / 3, 1 / 3, 1 / 3),
    "E3_agreement_heavy": ConfidenceWeights(0.70, 0.20, 0.10),
    "E4_biology_heavy": ConfidenceWeights(0.20, 0.70, 0.10),
}


def _feature_matrix(df: pd.DataFrame, features: Sequence[str]) -> pd.DataFrame:
    cols = {}
    for f in features:
        if f not in df.columns:
            continue
        v = pd.to_numeric(df[f], errors="coerce").astype(float)
        if f in LOG_FEATURES:
            v = np.log10(v.where(v > 0))
        cols[f] = v
    return pd.DataFrame(cols, index=df.index)


def biological_consistency(
    df: pd.DataFrame,
    tools: Sequence[str] = DEFAULT_TOOLS,
    features: Sequence[str] = BIO_FEATURES,
    min_bin_size: int = MIN_BIN_SIZE,
) -> pd.Series:
    """B(c): mean over tools and features of exp(-0.5 * robust |z|).

    Per tool, the profile is the per-bin median and MAD of each feature over
    that tool's bin. Bins smaller than ``min_bin_size`` or features that are
    missing give no evidence (NaN, skipped). Returns NaN when a contig has no
    evidence at all; compute_confidence treats that as 0.
    """
    feats = _feature_matrix(df, features)
    if feats.shape[1] == 0:
        return pd.Series(np.nan, index=df.index, name="biological")
    per_tool = []
    for tool in tools:
        lab = df[tool]
        mask = lab.notna()
        if not mask.any():
            per_tool.append(pd.Series(np.nan, index=df.index))
            continue
        sub = feats[mask]
        g = sub.groupby(lab[mask])
        med = g.transform("median")
        mad = (sub - med).abs().groupby(lab[mask]).transform("median")
        size = lab[mask].map(lab[mask].value_counts())
        scale = np.maximum(1.4826 * mad, 1e-6 * np.maximum(1.0, med.abs()))
        z = ((sub - med).abs() / scale).clip(upper=50)
        score = np.exp(-0.5 * z).mean(axis=1, skipna=True)  # mean over features
        score[size < min_bin_size] = np.nan
        s = pd.Series(np.nan, index=df.index)
        s.loc[mask] = score
        per_tool.append(s)
    return pd.concat(per_tool, axis=1).mean(axis=1, skipna=True).rename("biological")


def score_table(
    df: pd.DataFrame,
    weights: ConfidenceWeights = ConfidenceWeights(),
    tools: Sequence[str] = DEFAULT_TOOLS,
    tau: float = 0.5,
    overlap: str = "jaccard",
    single_tool_agreement: float = 0.35,
    features: Sequence[str] = BIO_FEATURES,
) -> pd.DataFrame:
    """Component scores A, B, V and confidence for every contig."""
    if not 0.0 <= single_tool_agreement <= 1.0:
        raise ValueError("single_tool_agreement must be in [0, 1]")
    agr = agreement_table(df, tools, tau, overlap)
    bio = biological_consistency(df, tools, features)
    n_tools = len(tools)
    out = agr.copy()
    a = agr["agreement"].copy()
    a[agr["n_assigned"] == 1] = single_tool_agreement
    out["A"] = a.fillna(0.0)
    out["B"] = bio.fillna(0.0)
    out["V"] = agr["n_assigned"] / n_tools
    return apply_weights(out, weights)


def apply_weights(components: pd.DataFrame, weights: ConfidenceWeights) -> pd.DataFrame:
    """Recompute confidence from stored A/B/V (used by the weight experiments)."""
    out = components.copy()
    conf = weights.agreement * out["A"] + weights.biological * out["B"] + weights.coverage * out["V"]
    conf = conf.clip(0.0, 1.0)
    conf[out["n_assigned"] == 0] = 0.0
    out["confidence"] = conf.astype(float)
    return out
