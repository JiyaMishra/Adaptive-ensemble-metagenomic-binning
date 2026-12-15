"""Parse real binner outputs into contig -> bin tables.

* MetaBAT2 / MaxBin2 write one FASTA per bin: the bin is the file name, members are the headers.
* VAMB writes a two-column TSV (cluster, contig).
A contig found in two bins of the same tool is an error (it would be double counted).
"""
from __future__ import annotations

import re
from pathlib import Path

import pandas as pd


class BinnerOutputError(ValueError):
    pass


# MetaBAT2 also writes bin.unbinned.fa / bin.lowDepth.fa / bin.tooShort.fa: contigs it did NOT bin.
NON_BIN_NAMES = {"unbinned", "lowdepth", "tooshort"}


def parse_bin_directory(directory: str | Path, pattern: str, strip: str = r"^bin\.?") -> pd.DataFrame:
    d = Path(directory)
    files = sorted(f for f in d.glob(pattern) if re.sub(strip, "", f.stem).lower() not in NON_BIN_NAMES)
    if not files:
        raise BinnerOutputError(f"no bin files matching {pattern!r} in {d}")
    rows = []
    for f in files:
        name = re.sub(strip, "", f.stem)
        with open(f) as fh:
            rows += [(line[1:].split()[0], name) for line in fh if line.startswith(">")]
    df = pd.DataFrame(rows, columns=["contig_id", "bin"])
    dup = df[df["contig_id"].duplicated(keep=False)]
    if len(dup):
        raise BinnerOutputError(f"{dup['contig_id'].nunique()} contigs appear in more than one bin of {d}")
    return df


def parse_vamb_clusters(tsv: str | Path) -> pd.DataFrame:
    t = Path(tsv)
    if not t.exists():
        raise BinnerOutputError(f"VAMB clusters file not found: {t}")
    df = pd.read_csv(t, sep="\t", dtype=str)
    if df.shape[1] < 2:
        raise BinnerOutputError(f"{t}: expected at least two columns (cluster, contig)")
    df = df.iloc[:, :2]; df.columns = ["bin", "contig_id"]
    if df["contig_id"].duplicated().any():
        raise BinnerOutputError("a contig appears in more than one VAMB cluster")
    return df[["contig_id", "bin"]]


def build_assignment_table(contigs, metabat: pd.DataFrame, maxbin: pd.DataFrame, vamb: pd.DataFrame,
                           features: pd.DataFrame | None = None) -> pd.DataFrame:
    """One row per assembly contig; every binner contig must exist in the assembly."""
    base = pd.DataFrame({"contig_id": list(contigs)})
    known = set(base["contig_id"])
    for name, t in (("metabat_bin", metabat), ("maxbin_bin", maxbin), ("vamb_bin", vamb)):
        foreign = set(t["contig_id"]) - known
        if foreign:
            raise BinnerOutputError(f"{name}: {len(foreign)} contigs are not in the assembly (e.g. {sorted(foreign)[:3]})")
        base = base.merge(t.rename(columns={"bin": name}), on="contig_id", how="left")
    if features is not None:
        f = features.rename(columns={"Contig_ID": "contig_id"})
        base = base.merge(f, on="contig_id", how="left")
    return base


def read_fasta_ids(path: str | Path) -> list[str]:
    with open(path) as fh:
        return [line[1:].split()[0] for line in fh if line.startswith(">")]


def read_fasta_lengths(path: str | Path) -> dict[str, int]:
    out, cur = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                cur = line[1:].split()[0]
                out[cur] = 0
            elif cur is not None:
                out[cur] += len(line.strip())
    return out


def apply_min_bin_size(table: pd.DataFrame, lengths: dict[str, int], min_bin_bp: int,
                       tools=("metabat_bin", "maxbin_bin", "vamb_bin")) -> pd.DataFrame:
    """Treat every bin shorter than ``min_bin_bp`` (total bp) as unassigned, for ALL tools alike.
    Contigs are never dropped from the table, only their tool label is cleared."""
    if min_bin_bp < 0:
        raise ValueError("min_bin_bp must be >= 0")
    out = table.copy()
    bp = out["contig_id"].map(lengths).astype(float)
    if bp.isna().any():
        raise BinnerOutputError("contigs missing from the length table")
    for t in tools:
        total = bp.groupby(out[t]).transform("sum")
        out.loc[out[t].notna() & (total < min_bin_bp), t] = pd.NA
    return out
