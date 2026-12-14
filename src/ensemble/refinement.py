"""Three assignment strategies over the harmonized binner outputs.

S1  consensus            majority vote over consensus clusters (control).
S2  confidence_guided    S1, but LOW-confidence contigs are left unassigned.
S3  adaptive_refinement  HIGH assignments are protected; MEDIUM/LOW contigs are
                         re-decided among the clusters proposed by the tools,
                         using reliability-weighted votes plus biological fit
                         to the cluster's HIGH-confidence profile. A contig
                         with no sufficiently supported candidate is left
                         unassigned; assignments are never forced.

Every contig gets exactly one row and one decision:
    retained       final cluster == S1 baseline cluster
    reassigned     final cluster differs from baseline (not empty)
    dropped        baseline assigned, final unassigned
    never_assigned no tool assigned it
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping, Sequence

import numpy as np
import pandas as pd

from .agreement import consensus_clusters
from .confidence import BIO_FEATURES, LOG_FEATURES, MIN_BIN_SIZE
from .harmonization import DEFAULT_TOOLS

STRATEGIES = ("consensus", "confidence_guided", "adaptive_refinement")


@dataclass(frozen=True)
class RefinementParams:
    tau: float = 0.5
    overlap: str = "jaccard"
    vote_weight: float = 0.6          # weight of vote share in candidate score
    accept_score: float = 0.5         # minimum candidate score
    min_bio: float = 0.3              # minimum biological fit when a profile exists
    min_margin: float = 0.05          # winner must beat runner-up by this much
    min_profile_size: int = MIN_BIN_SIZE


def _cluster_columns(df, tools, tau, overlap="jaccard"):
    cmap = consensus_clusters(df, tools, tau, overlap)
    cols = {}
    for t in tools:
        cols[t] = pd.Series(
            [cmap.get((t, b)) if isinstance(b, str) else None for b in df[t]],
            index=df.index,
            dtype=object,
        )
    return pd.DataFrame(cols), cmap


def _vote_baseline(clusters: pd.DataFrame, tools: Sequence[str], weights: Mapping[str, float] | None):
    """Winning cluster per contig by (weighted) votes; ties go to tool order."""
    result = []
    for row in clusters[list(tools)].itertuples(index=False):
        tally: dict[str, float] = {}
        first_seen: dict[str, int] = {}
        for i, c in enumerate(row):
            if c is None or (isinstance(c, float) and np.isnan(c)):
                continue
            tally[c] = tally.get(c, 0.0) + (weights[tools[i]] if weights else 1.0)
            first_seen.setdefault(c, i)
        if not tally:
            result.append(None)
            continue
        result.append(sorted(tally, key=lambda c: (-tally[c], first_seen[c]))[0])
    return pd.Series(result, index=clusters.index, dtype=object)


def _bio_matrix(df, features):
    cols = {}
    for f in features:
        if f in df.columns:
            v = pd.to_numeric(df[f], errors="coerce").astype(float)
            cols[f] = np.log10(v.where(v > 0)) if f in LOG_FEATURES else v
    return pd.DataFrame(cols, index=df.index)


def _profiles(bio: pd.DataFrame, cluster: pd.Series, member_mask: pd.Series, min_size: int):
    members = bio[member_mask & cluster.notna()]
    labels = cluster[members.index]
    med = members.groupby(labels).median()
    mad = (members - med.reindex(labels).to_numpy()).abs().groupby(labels).median()
    size = labels.value_counts()
    keep = size[size >= min_size].index
    return med.loc[med.index.intersection(keep)], mad.loc[mad.index.intersection(keep)]


def _fit(row_bio: pd.Series, med: pd.Series, mad: pd.Series) -> float:
    scale = np.maximum(1.4826 * mad, 1e-6 * np.maximum(1.0, med.abs()))
    z = ((row_bio - med).abs() / scale).clip(upper=50)
    s = np.exp(-0.5 * z).dropna()
    return float(s.mean()) if len(s) else np.nan


def refine(
    df: pd.DataFrame,
    scores: pd.DataFrame,
    tiers: Sequence[str],
    strategy: str = "adaptive_refinement",
    tools: Sequence[str] = DEFAULT_TOOLS,
    reliability: Mapping[str, float] | None = None,
    params: RefinementParams = RefinementParams(),
    features: Sequence[str] = BIO_FEATURES,
) -> pd.DataFrame:
    """Return one decision row per contig (same order as ``df``)."""
    if strategy not in STRATEGIES:
        raise ValueError(f"unknown strategy {strategy!r}; choose from {STRATEGIES}")
    if len(df) != len(scores) or len(df) != len(tiers):
        raise ValueError("df, scores and tiers must have the same length")
    tiers = pd.Series(np.asarray(tiers, dtype=object), index=df.index)
    clusters, _ = _cluster_columns(df, tools, params.tau, params.overlap)

    baseline = _vote_baseline(clusters, tools, None)
    final = baseline.copy()
    reason = pd.Series("majority_vote", index=df.index, dtype=object)
    reason[baseline.isna()] = "no_assignment"

    if strategy == "confidence_guided":
        low = tiers.eq("LOW") & baseline.notna()
        final[low] = None
        reason[low] = "low_confidence_not_forced"

    elif strategy == "adaptive_refinement":
        rel = dict(reliability) if reliability else {t: 1.0 for t in tools}
        missing = [t for t in tools if t not in rel]
        if missing:
            raise ValueError(f"reliability missing for tools: {missing}")
        if any(v < 0 or not np.isfinite(v) for v in rel.values()):
            raise ValueError("reliability values must be finite and non-negative")
        weighted = _vote_baseline(clusters, tools, rel)
        high = tiers.eq("HIGH")
        final[high] = weighted[high]
        reason[high & weighted.notna()] = "high_confidence_protected"

        bio = _bio_matrix(df, features)
        med, mad = _profiles(bio, final, high, params.min_profile_size)
        total_rel = sum(rel.values()) or 1.0
        for idx in df.index[~high.to_numpy() & baseline.notna().to_numpy()]:
            share: dict[str, float] = {}
            for t in tools:
                c = clusters.at[idx, t]
                if isinstance(c, str):
                    share[c] = share.get(c, 0.0) + rel[t] / total_rel
            scored = []
            for c, s in share.items():
                if c in med.index:
                    fit = _fit(bio.loc[idx], med.loc[c], mad.loc[c])
                else:
                    fit = np.nan
                if np.isnan(fit):
                    cand = s  # no profile evidence: vote share alone
                    bad_bio = False
                else:
                    cand = params.vote_weight * s + (1 - params.vote_weight) * fit
                    bad_bio = fit < params.min_bio
                scored.append((cand, c, bad_bio))
            scored.sort(key=lambda x: (-x[0], x[1]))
            best, runner = scored[0], (scored[1][0] if len(scored) > 1 else 0.0)
            if best[0] < params.accept_score:
                final[idx], reason[idx] = None, "no_candidate_above_score"
            elif best[2]:
                final[idx], reason[idx] = None, "biologically_inconsistent"
            elif best[0] - runner < params.min_margin:
                final[idx], reason[idx] = None, "ambiguous_between_candidates"
            else:
                final[idx], reason[idx] = best[1], "refined_best_candidate"

    decision = pd.Series("retained", index=df.index, dtype=object)
    decision[baseline.isna() & final.isna()] = "never_assigned"
    decision[baseline.notna() & final.isna()] = "dropped"
    decision[baseline.notna() & final.notna() & (baseline != final)] = "reassigned"

    selected_tool = pd.Series(None, index=df.index, dtype=object)
    order = sorted(tools, key=lambda t: -(reliability or {}).get(t, 0.0)) if reliability else list(tools)
    for t in reversed(order):  # earliest in priority order wins
        m = final.notna() & clusters[t].eq(final)
        selected_tool[m] = t
    selected_tool[final.notna() & selected_tool.isna()] = "consensus_other"

    return pd.DataFrame(
        {
            "contig_id": df["contig_id"].to_numpy(),
            "baseline_cluster": baseline.to_numpy(),
            "final_cluster": final.to_numpy(),
            "decision": decision.to_numpy(),
            "reason": reason.to_numpy(),
            "selected_tool": selected_tool.to_numpy(),
            "strategy": strategy,
        }
    )
