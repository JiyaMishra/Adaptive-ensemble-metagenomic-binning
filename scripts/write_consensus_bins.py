"""Write one FASTA per final cluster (unassigned contigs are skipped) so CheckM2 / GUNC can score the ensemble."""
import argparse
from pathlib import Path

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--assembly", required=True); ap.add_argument("--decisions", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--min-contigs", type=int, default=1)
a = ap.parse_args()
dec = pd.read_csv(a.decisions).dropna(subset=["final_cluster"])
cluster = dict(zip(dec["contig_id"].astype(str), dec["final_cluster"].astype(str)))
sizes = dec["final_cluster"].value_counts()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
handles, written, cur = {}, 0, None
with open(a.assembly) as fh:
    for line in fh:
        if line.startswith(">"):
            cid = line[1:].split()[0]
            c = cluster.get(cid)
            cur = c if c is not None and sizes[c] >= a.min_contigs else None
            if cur is not None:
                if cur not in handles:   # (setdefault(open(...)) re-opened and truncated the file on every contig)
                    handles[cur] = open(out / f"{cur}.fa", "w")
                written += 1
        if cur is not None:
            handles[cur].write(line)
for h in handles.values():
    h.close()
print(f"{written} contigs written to {len(handles)} bin files in {out}")
