"""Cross-binner agreement from contig co-assignment overlap.

Bin names are never compared across tools. Two assignments of a contig are
*concordant* when the two bins that contain it share enough contigs:

    J(a, b) = |a ∩ b| / |a ∪ b|      concordant  <=>  J >= tau

Per-contig agreement A(c) is the mean Jaccard over pairs of tools that both
assigned c. A tool that left c unassigned contributes no pair (it neither
agrees nor disagrees); that is reflected in the coverage term V(c) instead.
"""
from __future__ import annotations

from itertools import combinations
from typing import Sequence

import numpy as np
import pandas as pd

from .harmonization import DEFAULT_TOOLS

CATEGORIES = ("unanimous", "majority", "disagreement", "single", "none")


OVERLAPS = ("jaccard", "containment")


def _overlap(inter, size_a, size_b, overlap: str):
    if overlap == "jaccard":
        return inter / (size_a + size_b - inter)
    if overlap == "containment":  # |a∩b| / min(|a|,|b|): robust to over-splitting and merging
        return inter / np.minimum(size_a, size_b)
    raise ValueError(f"overlap must be one of {OVERLAPS}")


def pair_jaccard(df: pd.DataFrame, tool_a: str, tool_b: str, overlap: str = "jaccard") -> pd.Series:
    """Bin overlap (Jaccard by default) of the bins containing each contig; NaN where either is unassigned."""
    sub = df[[tool_a, tool_b]].dropna()
    result = pd.Series(np.nan, index=df.index, dtype=float)
    if sub.empty:
        return result
    # bin sizes use the FULL bins (contigs the other tool left unassigned still
    # belong to the bin); the intersection can only contain co-assigned contigs.
    size_a = sub[tool_a].map(df[tool_a].value_counts())
    size_b = sub[tool_b].map(df[tool_b].value_counts())
    inter = sub.groupby([tool_a, tool_b])[tool_a].transform("size")
    result.loc[sub.index] = _overlap(inter, size_a, size_b, overlap).astype(float)
    return result


def agreement_table(
    df: pd.DataFrame, tools: Sequence[str] = DEFAULT_TOOLS, tau: float = 0.5, overlap: str = "jaccard"
) -> pd.DataFrame:
    """Per-contig agreement score, category and counts.

    Columns: n_assigned, agreement (NaN if <2 tools assigned), n_pairs,
    n_concordant_pairs, category.
    """
    if not 0.0 < tau <= 1.0:
        raise ValueError("tau must be in (0, 1]")
    pair_scores = {
        (a, b): pair_jaccard(df, a, b, overlap) for a, b in combinations(tools, 2)
    }
    n_assigned = df[list(tools)].notna().sum(axis=1)
    if pair_scores:
        stack = pd.concat(pair_scores.values(), axis=1)
        agreement = stack.mean(axis=1, skipna=True)  # NaN when no pair exists
        n_pairs = stack.notna().sum(axis=1)
        n_conc = (stack >= tau).sum(axis=1)
    else:
        agreement = pd.Series(np.nan, index=df.index)
        n_pairs = pd.Series(0, index=df.index)
        n_conc = pd.Series(0, index=df.index)

    category = pd.Series("none", index=df.index, dtype=object)
    category[n_assigned == 1] = "single"
    multi = n_assigned >= 2
    # unanimous: every pair concordant. majority: >=2 assigned tools agree
    # (with 3 assigned tools: at least one concordant pair) but not all.
    unanimous = multi & (n_pairs > 0) & (n_conc == n_pairs)
    majority = multi & ~unanimous & (n_conc >= 1)
    disagree = multi & ~unanimous & ~majority
    category[unanimous] = "unanimous"
    category[majority] = "majority"
    category[disagree] = "disagreement"

    return pd.DataFrame(
        {
            "contig_id": df["contig_id"],
            "n_assigned": n_assigned.astype(int),
            "agreement": agreement,
            "n_pairs": n_pairs.astype(int),
            "n_concordant_pairs": n_conc.astype(int),
            "category": category,
        }
    )


def consensus_clusters(
    df: pd.DataFrame, tools: Sequence[str] = DEFAULT_TOOLS, tau: float = 0.5, overlap: str = "jaccard"
) -> dict[tuple[str, str], str]:
    """Map every (tool, bin) to a consensus cluster id.

    (tool, bin) nodes are joined when their Jaccard overlap is >= tau;
    connected components (union-find) become consensus clusters. Deterministic:
    ids are ordered by the smallest member label.
    """
    parent: dict[tuple[str, str], tuple[str, str]] = {}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x, y):
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[max(rx, ry)] = min(rx, ry)

    for tool in tools:
        for b in df[tool].dropna().unique():
            parent[(tool, b)] = (tool, b)
    for a, b in combinations(tools, 2):
        sub = df[[a, b]].dropna()
        if sub.empty:
            continue
        counts = sub.groupby([a, b]).size()
        size_a = df[a].value_counts()
        size_b = df[b].value_counts()
        for (ba, bb), inter in counts.items():
            if _overlap(inter, size_a[ba], size_b[bb], overlap) >= tau:
                union((a, ba), (b, bb))
    roots = sorted({find(n) for n in parent})
    names = {r: f"C{i:05d}" for i, r in enumerate(roots)}
    return {n: names[find(n)] for n in parent}
