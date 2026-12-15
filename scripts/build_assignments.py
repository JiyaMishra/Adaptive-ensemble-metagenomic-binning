"""Build the assignment table (contig_id, metabat_bin, maxbin_bin, vamb_bin + features) from real binner output.

python scripts/build_assignments.py --assembly A.fa --metabat DIR --maxbin DIR --vamb clusters.tsv \
       --features featurematrix.csv --out assignments.csv
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.binning.parsers import apply_min_bin_size, read_fasta_lengths, build_assignment_table, parse_bin_directory, parse_vamb_clusters, read_fasta_ids

ap = argparse.ArgumentParser()
ap.add_argument("--assembly", required=True); ap.add_argument("--metabat", required=True)
ap.add_argument("--maxbin", required=True); ap.add_argument("--vamb", required=True)
ap.add_argument("--features"); ap.add_argument("--out", required=True)
ap.add_argument("--min-bin-bp", type=int, default=0, help="bins smaller than this (total bp) become unassigned for every tool")
a = ap.parse_args()
table = build_assignment_table(
    read_fasta_ids(a.assembly), parse_bin_directory(a.metabat, "bin*.fa", r"^bin\."),
    parse_bin_directory(a.maxbin, "*.fasta", r"^bin\."), parse_vamb_clusters(a.vamb),
    pd.read_csv(a.features) if a.features else None)
if a.min_bin_bp:
    table = apply_min_bin_size(table, read_fasta_lengths(a.assembly), a.min_bin_bp)
Path(a.out).parent.mkdir(parents=True, exist_ok=True)
table.to_csv(a.out, index=False)
print(f"{len(table)} contigs; assigned: " + ", ".join(f"{c}={table[c].notna().sum()}" for c in ("metabat_bin", "maxbin_bin", "vamb_bin")))
