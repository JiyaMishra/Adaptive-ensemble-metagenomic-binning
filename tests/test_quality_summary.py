import subprocess, sys
import pandas as pd

def test_summarize_checkm2_report(tmp_path):
    d = tmp_path / "q" / "m1" / "checkm2"; d.mkdir(parents=True)
    (d / "quality_report.tsv").write_text("Name\tCompleteness\tContamination\nb1\t95\t2\nb2\t60\t8\nb3\t20\t1\nb4\t92\t6\n")
    out = tmp_path / "o.csv"
    subprocess.run([sys.executable, "scripts/summarize_quality.py", "--root", str(tmp_path / "q"), "--out", str(out)], check=True)
    r = pd.read_csv(out).iloc[0]
    assert (r.bins, r.HQ, r.MQ) == (4, 1, 2)
