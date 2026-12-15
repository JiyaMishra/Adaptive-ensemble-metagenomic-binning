"""
Confidence-Guided Refinement

Reads:
- adaptive weights
- MetaBAT2 assignments
- MaxBin2 assignments
- VAMB assignments

Chooses the final bin assignment for every contig.

Output:
framework/results/ensemble/final_bins.csv
"""

from pathlib import Path
import os

import pandas as pd


# =====================================================
# Paths
# =====================================================

PROJECT_ROOT = Path(__file__).resolve().parents[2]

RESULTS = PROJECT_ROOT / "results"

WEIGHTS = (
    RESULTS
    / "ensemble"
    / "weights.csv"
)

METABAT = (
    RESULTS
    / "metabat2"
    / "metabat_assignments.csv"
)

MAXBIN = (
    RESULTS
    / "maxbin2"
    / "maxbin_assignments.csv"
)

VAMB = (
    RESULTS
    / "vamb"
    / "vamb_assignments.csv"
)

OUTPUT = (
    RESULTS
    / "ensemble"
    / "final_bins.csv"
)



# Tie-break / documented priority when weights are equal.
TOOL_PRIORITY = ("MetaBAT2", "MaxBin2", "VAMB")
_COLUMNS = {"MetaBAT2": ("metabat_weight", "metabat_bin"),
            "MaxBin2": ("maxbin_weight", "maxbin_bin"),
            "VAMB": ("vamb_weight", "vamb_bin")}


def select_final(row):
    """Pick the highest-weight tool AMONG THE TOOLS THAT ACTUALLY ASSIGNED the contig.

    A tool with no bin for this contig can never be selected (the earlier version
    could pick it and emit an empty bin). Equal weights fall back to TOOL_PRIORITY.
    If no tool assigned the contig the result is an explicit UNASSIGNED row.
    """
    candidates = []
    for rank, tool in enumerate(TOOL_PRIORITY):
        weight_col, bin_col = _COLUMNS[tool]
        if pd.notna(row[bin_col]):
            weight = row[weight_col]
            candidates.append((-(0.0 if pd.isna(weight) else float(weight)), rank, tool, row[bin_col]))
    if not candidates:
        return {"contig_id": row["contig_id"], "selected_tool": "UNASSIGNED",
                "final_bin": None, "confidence": 0.0, "reason": "no_tool_assignment"}
    neg_w, _, tool, chosen_bin = min(candidates)
    return {"contig_id": row["contig_id"], "selected_tool": tool, "final_bin": chosen_bin,
            "confidence": round(-neg_w, 4), "reason": "highest_weight_among_assigning_tools"}


# =====================================================
# Main
# =====================================================

def main():

    weights = pd.read_csv(WEIGHTS)

    metabat = pd.read_csv(METABAT)
    metabat.columns = ["contig_id", "metabat_bin"]

    maxbin = pd.read_csv(MAXBIN)
    maxbin.columns = ["contig_id", "maxbin_bin"]

    vamb = pd.read_csv(VAMB)
    vamb.columns = ["contig_id", "vamb_bin"]

    df = weights.merge(
        metabat,
        on="contig_id",
        how="left",
    )

    df = df.merge(
        maxbin,
        on="contig_id",
        how="left",
    )

    df = df.merge(
        vamb,
        on="contig_id",
        how="left",
    )

    final = [select_final(row) for _, row in df.iterrows()]

    final_df = pd.DataFrame(final)

    os.makedirs(
        OUTPUT.parent,
        exist_ok=True,
    )

    final_df.to_csv(
        OUTPUT,
        index=False,
    )

    print()
    print("Confidence-guided refinement complete!")
    print(f"Contigs : {len(final_df)}")
    print(f"Saved to:\n{OUTPUT}")


if __name__ == "__main__":
    main()