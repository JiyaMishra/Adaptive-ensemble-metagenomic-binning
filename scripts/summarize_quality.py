"""Summarize CheckM2 (+GUNC) per method: HQ (>=90 comp, <5 cont), MQ (>=50, <10), contamination, GUNC pass rate."""
import argparse
from pathlib import Path
import pandas as pd

ap = argparse.ArgumentParser(); ap.add_argument("--root", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
rows = []
for d in sorted(Path(a.root).iterdir()):
    q = d / "checkm2" / "quality_report.tsv"
    if not q.exists():
        continue
    t = pd.read_csv(q, sep="\t"); c, k = t["Completeness"], t["Contamination"]
    r = {"method": d.name, "bins": len(t), "HQ": int(((c >= 90) & (k < 5)).sum()), "MQ": int(((c >= 50) & (k < 10) & ~((c >= 90) & (k < 5))).sum()),
         "mean_completeness": round(c.mean(), 2), "mean_contamination": round(k.mean(), 2)}
    g = list(d.glob("gunc/GUNC.*maxCSS_level.tsv"))
    if g:
        gt = pd.read_csv(g[0], sep="\t"); r["gunc_pass_rate"] = round(gt["pass.GUNC"].astype(str).str.lower().eq("true").mean(), 3)
    rows.append(r)
out = pd.DataFrame(rows).sort_values(["HQ", "MQ"], ascending=False)
out.to_csv(a.out, index=False); print(out.to_string(index=False))
