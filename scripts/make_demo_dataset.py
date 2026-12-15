"""Build a small, realistic-looking demo metagenome that runs on a laptop (about 10 MB, a few seconds).

Writes data/demo/:
  assembly.fa              contigs (FASTA, megahit-style headers) sampled from per-genome Markov models
  depth.txt                MetaBAT-style depth table
  binners/{metabat,maxbin,vamb}_assignments.csv   same 'Contig,Bin' format as the real wrappers
  assignments.csv          merged table used by the ensemble (3 bin columns + length/coverage/gc/entropy, measured from the sequences)
  ground_truth.csv         contig -> true genome (only available because the data are synthetic)
Binner behaviour is simulated: wrong/unassigned contigs, merged and split genomes, VAMB singleton clusters, MetaBAT2 tiny bins.
SYNTHETIC: it shows that every feature runs end to end; it is not evidence for any claim about real data."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from src.evaluation.simulate import simulate_dataset

ap = argparse.ArgumentParser()
ap.add_argument("--out", default="data/demo"); ap.add_argument("--n-genomes", type=int, default=12)
ap.add_argument("--contigs-per-genome", type=int, default=70); ap.add_argument("--seed", type=int, default=7)
a = ap.parse_args()
rng = np.random.default_rng(a.seed)
out = Path(a.out); (out / "binners").mkdir(parents=True, exist_ok=True)

d = simulate_dataset(a.n_genomes, a.contigs_per_genome, seed=a.seed, split_prob=0.25, merge_prob=0.15,
                     tool_accuracy=(0.88, 0.80, 0.84), tool_unassigned=(0.03, 0.10, 0.30))
d["contig_id"] = [f"k141_{n}" for n in rng.permutation(10**5)[:len(d)] ]  # megahit-style ids, no genome hint
d = d.sample(frac=1, random_state=a.seed).reset_index(drop=True)
d["length"] = (d["length"] * 1.3).astype(int).clip(1500, 120_000)
genomes = sorted(d["genome"].unique())
# per-genome order-1 Markov chain whose stationary GC is the genome's GC, plus a genome-specific dinucleotide bias
chains = {}
for g, gc in zip(genomes, d.groupby("genome")["gc_content"].mean().reindex(genomes)):
    base = np.array([(100 - gc) / 200, gc / 200, gc / 200, (100 - gc) / 200])  # A C G T
    T = np.tile(base, (4, 1)) * rng.uniform(0.7, 1.3, (4, 4)); chains[g] = T / T.sum(1, keepdims=True)
LET = np.array(list("ACGT"))

def sample(n, T):
    r = rng.random(n); s = np.empty(n, dtype=np.int8); s[0] = rng.integers(4)
    cum = T.cumsum(1)
    for i in range(1, n):
        s[i] = np.searchsorted(cum[s[i - 1]], r[i])
    return s.clip(0, 3)

gc_m, ent_m = [], []
with open(out / "assembly.fa", "w") as fa:
    for i, row in d.iterrows():
        s = sample(int(row["length"]), chains[row["genome"]])
        cnt = np.bincount(s, minlength=4) / len(s)
        gc_m.append(100 * (cnt[1] + cnt[2])); p = cnt[cnt > 0]; ent_m.append(float(-(p * np.log2(p)).sum()))
        seq = "".join(LET[s])
        fa.write(f">{row.contig_id} flag=1 multi={row.coverage:.4f} len={len(seq)}\n{seq}\n")
d["gc_content"] = gc_m; d["entropy"] = ent_m; d["coverage"] = d["coverage"].round(4)
d[["contig_id", "length", "coverage"]].rename(columns={"contig_id": "contigName", "length": "contigLen", "coverage": "totalAvgDepth"}).assign(
    **{"sample1": d["coverage"], "sample1-var": (d["coverage"] * 0.1).round(4)}).to_csv(out / "depth.txt", sep="\t", index=False)
# real-looking bin names (keep each tool's own numbering, never aligned across tools)
import re
def rename(col, fmt):
    ids = {v: i for i, v in enumerate(sorted(d[col].dropna().unique(), key=lambda z: int(re.sub(r"\D", "", str(z)) or 0)), 1)}
    d[col] = d[col].map(lambda x: np.nan if pd.isna(x) else fmt(ids[x]))
rename("metabat_bin", lambda i: f"metabat_bin.{i}"); rename("maxbin_bin", lambda i: f"maxbin.{i:03d}"); rename("vamb_bin", lambda i: f"vamb_{i}")
for col, name in (("metabat_bin", "metabat"), ("maxbin_bin", "maxbin"), ("vamb_bin", "vamb")):
    x = d[["contig_id", col]].dropna().rename(columns={"contig_id": "Contig", col: "Bin"}); x.to_csv(out / "binners" / f"{name}_assignments.csv", index=False)
d[["contig_id", "metabat_bin", "maxbin_bin", "vamb_bin", "length", "coverage", "gc_content", "entropy"]].to_csv(out / "assignments.csv", index=False)
d[["contig_id", "genome"]].to_csv(out / "ground_truth.csv", index=False)
print(f"{len(d)} contigs, {d.length.sum()/1e6:.1f} Mbp, {len(genomes)} genomes -> {out}")
