"""Stage-by-stage contig accounting with hard invariants.

Every count in the audit is computed from the tables themselves (never typed
in) and tagged with the stage it belongs to. ``check_invariants`` raises
AccountingError when contigs are lost, duplicated, or counted in more than one
mutually exclusive category.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Sequence

import pandas as pd

from .agreement import CATEGORIES
from .harmonization import DEFAULT_TOOLS


class AccountingError(AssertionError):
    pass


def build_audit(
    assign: pd.DataFrame,
    agreement: pd.DataFrame,
    tiers: Sequence[str],
    decisions: pd.DataFrame,
    tools: Sequence[str] = DEFAULT_TOOLS,
) -> dict:
    n = len(assign)
    tiers = pd.Series(list(tiers))
    audit: dict = {
        "stage_1_input": {"input_contigs": n},
        "stage_2_binners": {
            "assigned_by_tool": {t: int(assign[t].notna().sum()) for t in tools},
            "bins_by_tool": {t: int(assign[t].nunique()) for t in tools},
            "assigned_by_any_tool": int(assign[list(tools)].notna().any(axis=1).sum()),
            "assigned_by_no_tool": int((~assign[list(tools)].notna().any(axis=1)).sum()),
        },
        "stage_3_agreement": {c: int((agreement["category"] == c).sum()) for c in CATEGORIES},
        "stage_4_confidence": {k: int((tiers == k).sum()) for k in ("HIGH", "MEDIUM", "LOW")},
        "stage_5_refinement": {
            "strategy": str(decisions["strategy"].iloc[0]) if len(decisions) else None,
            "retained": int((decisions["decision"] == "retained").sum()),
            "reassigned": int((decisions["decision"] == "reassigned").sum()),
            "dropped": int((decisions["decision"] == "dropped").sum()),
            "never_assigned": int((decisions["decision"] == "never_assigned").sum()),
            "final_assigned": int(decisions["final_cluster"].notna().sum()),
            "final_unassigned": int(decisions["final_cluster"].isna().sum()),
            "selected_from_tool": {
                str(k): int(v)
                for k, v in decisions["selected_tool"].value_counts(dropna=True).items()
            },
            "clusters_before": int(decisions["baseline_cluster"].nunique()),
            "clusters_after": int(decisions["final_cluster"].nunique()),
        },
    }
    check_invariants(audit)
    return audit


def check_invariants(audit: dict) -> None:
    n = audit["stage_1_input"]["input_contigs"]
    s2, s3, s4, s5 = (audit[k] for k in ("stage_2_binners", "stage_3_agreement", "stage_4_confidence", "stage_5_refinement"))
    problems = []
    if s2["assigned_by_any_tool"] + s2["assigned_by_no_tool"] != n:
        problems.append("stage 2: assigned + unassigned != input")
    if sum(s3.values()) != n:
        problems.append(f"stage 3: agreement categories sum to {sum(s3.values())}, input is {n}")
    if sum(s4.values()) != n:
        problems.append(f"stage 4: tiers sum to {sum(s4.values())}, input is {n}")
    if s5["retained"] + s5["reassigned"] + s5["dropped"] + s5["never_assigned"] != n:
        problems.append("stage 5: decisions do not sum to input")
    if s5["final_assigned"] + s5["final_unassigned"] != n:
        problems.append("stage 5: final assigned + unassigned != input")
    if sum(s5["selected_from_tool"].values()) != s5["final_assigned"]:
        problems.append("stage 5: selected-from-tool counts != final assigned")
    if s5["never_assigned"] != s2["assigned_by_no_tool"]:
        problems.append("stage 5: never_assigned != contigs no tool assigned")
    if s5["final_assigned"] > s2["assigned_by_any_tool"]:
        problems.append("stage 5: more contigs assigned than any tool offered (forced assignment)")
    if problems:
        raise AccountingError("; ".join(problems))


def write_audit(audit: dict, out_dir: str | Path) -> tuple[Path, Path]:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    jp, mp = out / "audit.json", out / "audit.md"
    jp.write_text(json.dumps(audit, indent=2, sort_keys=True))
    lines = ["# Contig accounting audit", ""]
    for stage, body in audit.items():
        lines.append(f"## {stage}")
        for k, v in body.items():
            lines.append(f"- {k}: {v}")
        lines.append("")
    mp.write_text("\n".join(lines))
    return jp, mp
