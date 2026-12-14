"""Assignment-confidence model: the explicit target that SHAP explains.

Input  : per-contig ensemble + biological features.
Output : estimated probability that the consensus assignment is correct.
Labels : ground-truth correctness from benchmark data (training genomes only).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier

FEATURES = ("A", "B", "V", "n_assigned", "n_concordant_pairs", "log_length", "coverage", "gc_content", "entropy")


def build_features(components: pd.DataFrame, contigs: pd.DataFrame) -> pd.DataFrame:
    """Model matrix aligned to ``components`` rows. Missing raw features -> 0."""
    X = pd.DataFrame(index=components.index)
    for c in ("A", "B", "V", "n_assigned", "n_concordant_pairs"):
        X[c] = components[c].astype(float)
    length = pd.to_numeric(contigs.get("length"), errors="coerce") if "length" in contigs else pd.Series(np.nan, index=contigs.index)
    X["log_length"] = np.log10(length.where(length > 0)).fillna(0.0).to_numpy()
    for c in ("coverage", "gc_content", "entropy"):
        X[c] = pd.to_numeric(contigs[c], errors="coerce").fillna(0.0).to_numpy() if c in contigs else 0.0
    return X[list(FEATURES)]


@dataclass
class AssignmentConfidenceModel:
    n_estimators: int = 200
    max_depth: int | None = 8
    seed: int = 42
    model: RandomForestClassifier | None = None
    constant_: float | None = None  # used when training labels have one class

    def fit(self, X: pd.DataFrame, y) -> "AssignmentConfidenceModel":
        y = np.asarray(y, dtype=int)
        if len(X) != len(y) or len(y) == 0:
            raise ValueError("X and y must be non-empty and equal length")
        if np.unique(y).size < 2:
            self.constant_, self.model = float(y[0]), None
            return self
        self.constant_ = None
        self.model = RandomForestClassifier(
            n_estimators=self.n_estimators, max_depth=self.max_depth,
            random_state=self.seed, n_jobs=1, class_weight="balanced_subsample",
        ).fit(X.to_numpy(), y)
        return self

    def predict_proba(self, X: pd.DataFrame) -> np.ndarray:
        if self.model is None:
            if self.constant_ is None:
                raise RuntimeError("model is not fitted")
            return np.full(len(X), self.constant_)
        return self.model.predict_proba(X.to_numpy())[:, 1]
