"""Tools for auditing the ORIGINAL framework/ outputs.

* ``legacy_thresholds``  reproduces framework/src/models/confidence_engine.py tiering
  (skew-scaled IQR) so legacy and new tier counts can be compared on the same scores.
* ``reconcile``          cross-checks the legacy result files for row-count, dataset and
  selector inconsistencies and returns findings (machine-readable).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from .calibration import Thresholds


def legacy_thresholds(scores) -> Thresholds:
    """Same rule as the original confidence_engine.calculate_adaptive_thresholds
    (skew-scaled IQR, median/MAD fallback when IQR is degenerate)."""
    s = np.asarray(scores, dtype=float)
    s = s[np.isfinite(s)]
    if s.size == 0:
        raise ValueError("no finite scores")
    q1, med, q3 = np.percentile(s, [25, 50, 75])
    iqr = float(q3 - q1)
    lo_, hi_ = float(s.min()), float(s.max())
    tol = np.finfo(float).eps * max(1.0, abs(float(med)), hi_ - lo_)
    if hi_ - lo_ <= tol:
        return Thresholds(lo_, lo_, "legacy_zero_variance")
    skew = float(stats.skew(s, bias=False)) if s.size > 2 else 0.0
    skew = skew if np.isfinite(skew) else 0.0
    if iqr <= tol:
        mad = float(np.median(np.abs(s - med)))
        return Thresholds(max(lo_, float(med - 1.25 * mad)), min(hi_, float(med + 1.25 * mad)), "legacy_mad")
    return Thresholds(max(lo_, float(q1 - max(skew, 0) * iqr)), min(hi_, float(q3 + max(-skew, 0) * iqr)),
                      "legacy_skew_iqr")


def legacy_tiers(scores, th: Thresholds) -> np.ndarray:
    """Original semantics: LOW if score < low, HIGH if score > high (strict), else MEDIUM."""
    s = np.asarray(scores, dtype=float)
    t = np.full(s.shape, "MEDIUM", dtype=object)
    if th.method == "legacy_zero_variance":
        return t
    t[s < th.low] = "LOW"
    t[s > th.high] = "HIGH"
    return t


def _read(path: Path):
    return pd.read_csv(path) if path.exists() else None


def reconcile(results_dir: str | Path, feature_matrix: str | Path | None = None) -> dict:
    """Cross-check legacy files under ``results_dir`` (framework/results).

    Returns {"files": {...counts...}, "findings": [str, ...]}. Findings are facts
    computed from the files (never hard-coded)."""
    r = Path(results_dir)
    files = {
        "ensemble_dataframe": r / "ensemble_dataframe.csv",
        "confidence_scores": r / "confidence_scores.csv",
        "adaptive_decisions": r / "adaptive_decisions.csv",
        "final_bins": r / "ensemble" / "final_bins.csv",
        "metabat": r / "metabat2" / "metabat_assignments.csv",
        "maxbin": r / "maxbin2" / "maxbin_assignments.csv",
        "vamb": r / "vamb" / "vamb_assignments.csv",
    }
    tables = {k: _read(v) for k, v in files.items()}
    info, findings = {}, []
    for k, t in tables.items():
        if t is None:
            info[k] = None
            findings.append(f"{k}: file missing ({files[k]})")
        else:
            info[k] = {"rows": int(len(t)), "contigs": int(t.iloc[:, 0].astype(str).nunique())}
            if len(t) and t.iloc[:, 0].duplicated().any():
                findings.append(f"{k}: duplicated contig ids")
    ens = tables["ensemble_dataframe"]
    if ens is not None:
        for col, label in (("metabat_bin", "MetaBAT2"), ("maxbin_bin", "MaxBin2"), ("vamb_bin", "VAMB")):
            n = int(ens[col].notna().sum()) if col in ens else 0
            info.setdefault("assigned_by_tool", {})[label] = n
            if n == 0:
                findings.append(f"{label} assigned 0 contigs in ensemble_dataframe: not a three-binner ensemble")
    if feature_matrix is not None and Path(feature_matrix).exists() and ens is not None:
        fm = pd.read_csv(feature_matrix, usecols=lambda c: c.lower() == "contig_id")
        fm_ids = set(fm.iloc[:, 0].astype(str))
        ens_ids = set(ens["contig_id"].astype(str))
        info["feature_matrix_contigs"] = len(fm_ids)
        if ens_ids != fm_ids:
            findings.append(
                f"dataset mismatch: ensemble_dataframe has {len(ens_ids)} contigs, feature matrix has {len(fm_ids)}; "
                f"{len(ens_ids & fm_ids)} in common")
    ad, fb = tables["adaptive_decisions"], tables["final_bins"]
    if ad is not None and fb is not None:
        a = ad.set_index(ad["contig_id"].astype(str))["selected_bin"]
        f = fb.set_index(fb["contig_id"].astype(str))["final_bin"]
        common = a.index.intersection(f.index)
        both = [i for i in common if pd.notna(a[i]) and pd.notna(f[i])]
        only_a = [i for i in common if pd.notna(a[i]) and pd.isna(f[i])]
        only_f = [i for i in common if pd.isna(a[i]) and pd.notna(f[i])]
        info["selector_comparison"] = {
            "adaptive_decisions_assigned": int(a.notna().sum()), "final_bins_assigned": int(f.notna().sum()),
            "assigned_in_both": len(both), "assigned_only_in_adaptive_decisions": len(only_a),
            "assigned_only_in_final_bins": len(only_f)}
        findings.append(
            f"two different selectors disagree: adaptive_decisions assigns {int(a.notna().sum())} contigs, "
            f"final_bins assigns {int(f.notna().sum())} ({len(only_a)} only in the former, {len(only_f)} only in the latter)")
        if ens is not None and "selected_tool" in fb:
            cols = {"MetaBAT2": "metabat_bin", "MaxBin2": "maxbin_bin", "VAMB": "vamb_bin"}
            e = ens.set_index(ens["contig_id"].astype(str))
            bad = 0
            for cid, tool in zip(fb["contig_id"].astype(str), fb["selected_tool"]):
                col = cols.get(tool)
                if col and cid in e.index and pd.isna(e.at[cid, col]):
                    bad += 1
            info["final_bins_selected_tool_without_assignment"] = bad
            if bad:
                findings.append(f"final_bins: {bad} contigs were 'selected' from a tool that did not assign them")
    return {"files": info, "findings": findings}
