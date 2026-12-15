import subprocess, sys
import pandas as pd

def test_demo_dataset_builds_and_is_consistent(tmp_path):
    subprocess.run([sys.executable, "scripts/make_demo_dataset.py", "--out", str(tmp_path), "--n-genomes", "4", "--contigs-per-genome", "10"],
                   check=True, env={"PYTHONPATH": ".", "PATH": "/usr/bin:/usr/local/bin"})
    a = pd.read_csv(tmp_path / "assignments.csv"); t = pd.read_csv(tmp_path / "ground_truth.csv")
    ids = [l[1:].split()[0] for l in open(tmp_path / "assembly.fa") if l.startswith(">")]
    assert set(ids) == set(a.contig_id) == set(t.contig_id) and len(ids) == len(set(ids))
    assert not any(c.startswith("g") for c in ids)                      # no genome hint in ids
    assert {"metabat_bin", "maxbin_bin", "vamb_bin", "length", "coverage", "gc_content", "entropy"} <= set(a.columns)
