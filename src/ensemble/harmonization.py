"""Harmonize per-binner assignment tables into one validated table.

Output convention: one row per contig, one column per tool, value is a string
bin label or NaN when the tool left the contig unassigned.
"""
from __future__ import annotations

from typing import Sequence

import numpy as np
import pandas as pd

DEFAULT_TOOLS = ("metabat_bin", "maxbin_bin", "vamb_bin")
UNASSIGNED_TOKENS = {"", "na", "nan", "none", "null", "-1", "unbinned", "unassigned", "."}


class HarmonizationError(ValueError):
    """Raised when assignment input is malformed."""


def _clean_label(value):
    if value is None:
        return np.nan
    if isinstance(value, float) and np.isnan(value):
        return np.nan
    text = str(value).strip()
    if text.lower() in UNASSIGNED_TOKENS:
        return np.nan
    # 3.0 -> "3" so integer bins read back from CSV match string bins.
    try:
        as_float = float(text)
        if as_float.is_integer():
            text = str(int(as_float))
    except ValueError:
        pass
    return text


def harmonize(df: pd.DataFrame, tools: Sequence[str] = DEFAULT_TOOLS) -> pd.DataFrame:
    """Validate and normalise an assignment table.

    Raises HarmonizationError on missing columns, empty/duplicate contig ids or
    an empty table. Never drops or invents contigs.
    """
    if "contig_id" not in df.columns:
        raise HarmonizationError("missing required column 'contig_id'")
    missing = [t for t in tools if t not in df.columns]
    if missing:
        raise HarmonizationError(f"missing tool columns: {missing}")
    if len(tools) < 1:
        raise HarmonizationError("at least one tool column is required")
    if len(df) == 0:
        raise HarmonizationError("assignment table is empty")

    out = df.copy()
    out["contig_id"] = out["contig_id"].astype(str).str.strip()
    if (out["contig_id"] == "").any():
        raise HarmonizationError("empty contig_id found")
    dup = out["contig_id"][out["contig_id"].duplicated()]
    if len(dup):
        raise HarmonizationError(
            f"{dup.nunique()} duplicated contig_id values, e.g. {dup.iloc[0]!r}"
        )
    for tool in tools:
        out[tool] = out[tool].map(_clean_label).astype(object)
    return out.reset_index(drop=True)


def merge_tool_tables(tables: dict[str, pd.DataFrame], contigs: Sequence[str]) -> pd.DataFrame:
    """Build the assignment table from separate per-tool 2-column tables.

    Every contig in ``contigs`` appears exactly once; contigs a tool did not
    report become NaN. Contigs reported by a tool but absent from ``contigs``
    are an error (they would otherwise be silently lost).
    """
    base = pd.DataFrame({"contig_id": [str(c).strip() for c in contigs]})
    known = set(base["contig_id"])
    for tool, table in tables.items():
        if table.shape[1] < 2:
            raise HarmonizationError(f"{tool}: table needs contig and bin columns")
        t = table.iloc[:, :2].copy()
        t.columns = ["contig_id", tool]
        t["contig_id"] = t["contig_id"].astype(str).str.strip()
        if t["contig_id"].duplicated().any():
            raise HarmonizationError(f"{tool}: contig assigned to more than one bin")
        extra = set(t["contig_id"]) - known
        if extra:
            raise HarmonizationError(f"{tool}: {len(extra)} contigs not in the assembly")
        base = base.merge(t, on="contig_id", how="left")
    return harmonize(base, tuple(tables))
