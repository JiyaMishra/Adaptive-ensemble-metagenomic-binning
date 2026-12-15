import subprocess, sys
import pandas as pd

def test_bin_fastas_are_intact(tmp_path):
    fa = tmp_path / "a.fa"
    fa.write_text(">c1\nAAAA\n>c2\nCCCC\n>c3\nGGGG\n>c4\nTTTT\n")
    pd.DataFrame({"contig_id": ["c1", "c2", "c3", "c4"], "final_cluster": ["X", "Y", "X", "X"]}).to_csv(tmp_path / "d.csv", index=False)
    subprocess.run([sys.executable, "scripts/write_consensus_bins.py", "--assembly", str(fa), "--decisions", str(tmp_path / "d.csv"), "--out", str(tmp_path / "b")], check=True)
    x = (tmp_path / "b" / "X.fa").read_bytes()
    assert x == b">c1\nAAAA\n>c3\nGGGG\n>c4\nTTTT\n" and b"\0" not in x
    assert (tmp_path / "b" / "Y.fa").read_text() == ">c2\nCCCC\n"
