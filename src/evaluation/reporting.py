"""Run records and result tables, populated only from real executions."""
from __future__ import annotations

import hashlib
import json
import platform
import sys
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path

import pandas as pd

from .statistics import paired_comparison, summarize

PACKAGES = ("numpy", "pandas", "scipy", "scikit-learn", "shap", "PyYAML")


def file_sha256(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def config_hash(cfg: dict) -> str:
    return hashlib.sha256(json.dumps(cfg, sort_keys=True, default=str).encode()).hexdigest()[:16]


EXTERNAL_TOOLS = {
    "metabat2": ["metabat2", "--help"], "maxbin2": ["run_MaxBin.pl", "-v"], "vamb": ["vamb", "--version"],
    "checkm2": ["checkm2", "--version"], "gunc": ["gunc", "--version"], "drep": ["dRep", "-h"],
    "megahit": ["megahit", "--version"], "bwa": ["bwa"], "samtools": ["samtools", "--version"],
}


def external_tool_versions() -> dict:
    """First line of each tool's version/help output, or None when not installed.
    Recorded in every run record so binner versions are never left implicit."""
    import shutil
    import subprocess
    out = {}
    for name, cmd in EXTERNAL_TOOLS.items():
        if shutil.which(cmd[0]) is None:
            out[name] = None
            continue
        try:
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=20)
            text = (r.stdout + r.stderr).strip().splitlines()
            line = next((l for l in text if any(ch.isdigit() for ch in l)), text[0] if text else "")
            out[name] = line.strip()[:120] or "installed (version not reported)"
        except Exception as e:  # pragma: no cover
            out[name] = f"installed (version query failed: {type(e).__name__})"
    return out


def software_versions() -> dict:
    out = {"python": sys.version.split()[0], "platform": platform.platform()}
    out["external_tools"] = external_tool_versions()
    for p in PACKAGES:
        try:
            out[p] = metadata.version(p)
        except metadata.PackageNotFoundError:
            out[p] = None
    return out


def write_run_record(out_dir, run_id, cfg, seed, status, runtime_seconds=None, peak_memory_mb=None,
                     input_files=(), results=None) -> Path:
    rec = {
        "run_id": run_id,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "execution_status": status,
        "configuration_hash": config_hash(cfg),
        "configuration": cfg,
        "random_seed": seed,
        "software_versions": software_versions(),
        "input_files": {str(p): file_sha256(p) for p in input_files if Path(p).exists()},
        "runtime_seconds": runtime_seconds,
        "peak_memory_mb": peak_memory_mb,
        "results": results or {},
    }
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    path = out / f"run_{run_id}.json"
    path.write_text(json.dumps(rec, indent=2, default=str))
    return path


def aggregate_ablation(runs: pd.DataFrame, metric: str = "f1", baseline: str = "A1_majority_consensus") -> tuple[pd.DataFrame, pd.DataFrame]:
    """Mean/SD/CI per configuration across seeds, and paired comparisons of each
    configuration against ``baseline`` on ``metric`` (pairs = same seed)."""
    rows = []
    for name, g in runs.groupby("configuration", sort=False):
        s = summarize(g[metric])
        rows.append({"configuration": name, "metric": metric, **s})
    summary = pd.DataFrame(rows)
    comp = []
    piv = runs.pivot_table(index="seed", columns="configuration", values=metric)
    if baseline in piv.columns:
        for name in piv.columns:
            if name != baseline:
                comp.append({"configuration": name, "versus": baseline, "metric": metric,
                             **paired_comparison(piv[name].to_numpy(), piv[baseline].to_numpy())})
    return summary, pd.DataFrame(comp)
