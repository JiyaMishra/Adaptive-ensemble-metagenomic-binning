"""
Utility functions for the adaptive ensemble.

Loads feature matrix and outputs from all binners
and merges them into one dataframe.
"""

from pathlib import Path
import pandas as pd

# CloudArchitechture/
PROJECT_ROOT = Path(__file__).resolve().parents[3]


def load_feature_matrix():

    path = (
        PROJECT_ROOT
        / "data"
        / "processed"
        / "ERR13958310_1500"
        / "featurematrix.csv"
    )

    df = pd.read_csv(path)

    if "Contig_ID" in df.columns:
        df = df.rename(columns={"Contig_ID": "contig_id"})

    return df


def load_metabat():

    path = (
        PROJECT_ROOT
        / "framework"
        / "results"
        / "metabat2"
        / "metabat_assignments.csv"
    )

    if not path.exists():
        return pd.DataFrame(columns=["contig_id", "metabat_bin"])

    df = pd.read_csv(path)
    df.columns = ["contig_id", "metabat_bin"]

    return df


def load_maxbin():

    path = (
        PROJECT_ROOT
        / "framework"
        / "results"
        / "maxbin2"
        / "maxbin_assignments.csv"
    )

    if not path.exists():
        return pd.DataFrame(columns=["contig_id", "maxbin_bin"])

    df = pd.read_csv(path)
    df.columns = ["contig_id", "maxbin_bin"]

    return df


def load_vamb():

    path = (
        PROJECT_ROOT
        / "framework"
        / "results"
        / "vamb"
        / "vamb_assignments.csv"
    )

    if not path.exists():
        return pd.DataFrame(columns=["contig_id", "vamb_bin"])

    df = pd.read_csv(path)
    df.columns = ["contig_id", "vamb_bin"]

    return df


def build_ensemble_dataframe():

    features = load_feature_matrix()
    metabat = load_metabat()
    maxbin = load_maxbin()
    vamb = load_vamb()

    # Guard against mixing datasets (e.g. 494-contig binner tables with a 19,482-contig
    # feature matrix) and against silently empty binners.
    known = set(features["contig_id"].astype(str))
    for name, table in (("MetaBAT2", metabat), ("MaxBin2", maxbin), ("VAMB", vamb)):
        if len(table) == 0:
            print(f"WARNING: {name} produced no assignments; the ensemble has fewer than three binners.")
            continue
        foreign = set(table["contig_id"].astype(str)) - known
        if foreign:
            raise ValueError(
                f"{name}: {len(foreign)} of {len(table)} contigs are not in the feature matrix "
                f"(e.g. {sorted(foreign)[:3]}). The binner outputs and the feature matrix come from "
                "different datasets; re-run the binners on the configured assembly."
            )

    df = features.merge(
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

    output_path = (
        PROJECT_ROOT
        / "framework"
        / "results"
        / "ensemble_dataframe.csv"
    )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output_path, index=False)

    return df


if __name__ == "__main__":

    df = build_ensemble_dataframe()

    print("\nRows:", len(df))
    print("Columns:", len(df.columns))
    print("\nFirst five rows:\n")
    print(df.head())