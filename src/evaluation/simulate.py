"""Synthetic benchmark generator with known ground truth.

For testing and method development only. Results on this data demonstrate that
the code behaves as intended; they are NOT evidence for the paper's claims.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

TOOLS = ("metabat_bin", "maxbin_bin", "vamb_bin")


def simulate_dataset(
    n_genomes: int = 12,
    contigs_per_genome: int = 80,
    seed: int = 42,
    tool_accuracy=(0.88, 0.80, 0.84),
    tool_unassigned=(0.05, 0.12, 0.08),
    tools=TOOLS,
    split_prob: float = 0.0,
    merge_prob: float = 0.0,
    feature_noise: float = 1.0,
) -> pd.DataFrame:
    """split_prob: chance a tool splits a genome into two bins; merge_prob: chance it merges a
    genome into its neighbour's bin; feature_noise scales within-genome feature spread.
    Columns: contig_id, genome, length, coverage, gc_content, entropy, one
    column per tool. Bin labels are random per tool so names are never aligned
    across tools. Wrong assignments go to a random other genome's bin."""
    if n_genomes < 2 or contigs_per_genome < 1:
        raise ValueError("need >=2 genomes and >=1 contig per genome")
    rng = np.random.default_rng(seed)
    g_cov = rng.uniform(5, 60, n_genomes)
    g_gc = rng.uniform(30, 70, n_genomes)
    rows = []
    for g in range(n_genomes):
        n = max(1, int(rng.poisson(contigs_per_genome)))
        for i in range(n):
            rows.append(
                {
                    "contig_id": f"g{g}_c{i}",
                    "genome": f"G{g:03d}",
                    "_g": g,
                    "length": int(np.clip(rng.lognormal(8.0, 0.5), 1500, 200_000)),
                    "coverage": max(0.1, rng.normal(g_cov[g], 0.08 * feature_noise * g_cov[g])),
                    "gc_content": float(np.clip(rng.normal(g_gc[g], 1.5 * feature_noise), 0, 100)),
                    "entropy": float(np.clip(rng.normal(1.95, 0.03), 0, 2)),
                }
            )
    df = pd.DataFrame(rows)
    for t, acc, un in zip(tools, tool_accuracy, tool_unassigned):
        names = rng.permutation(n_genomes)  # random label per genome, per tool
        merged = {g: (g + 1) % n_genomes for g in range(n_genomes) if rng.random() < merge_prob}
        split = {g for g in range(n_genomes) if rng.random() < split_prob}
        labels = []
        for g in df["_g"]:
            r = rng.random()
            if r < un:
                labels.append(np.nan)
            elif r < un + (1 - un) * acc:
                gg = merged.get(g, g)
                suffix = "_b" if (g in split and rng.random() < 0.5) else ""
                labels.append(f"{t[:3]}_{names[gg]}{suffix}")
            else:
                other = int(rng.choice([x for x in range(n_genomes) if x != g]))
                labels.append(f"{t[:3]}_{names[other]}")
        df[t] = pd.Series(labels, dtype=object)
    return df.drop(columns="_g").sample(frac=1.0, random_state=seed).reset_index(drop=True)
