"""Paired statistics for comparing methods across independent samples/seeds.

The unit of replication is the sample (or dataset / seed), never the contig.
"""
from __future__ import annotations

import numpy as np
from scipy import stats


def summarize(values) -> dict:
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return {"n": 0, "mean": float("nan"), "sd": float("nan"), "ci95_low": float("nan"), "ci95_high": float("nan")}
    mean = float(v.mean())
    sd = float(v.std(ddof=1)) if v.size > 1 else 0.0
    if v.size > 1 and sd > 0:
        h = float(stats.t.ppf(0.975, v.size - 1) * sd / np.sqrt(v.size))
    else:
        h = 0.0
    return {"n": int(v.size), "mean": mean, "sd": sd, "ci95_low": mean - h, "ci95_high": mean + h}


def paired_comparison(a, b, n_boot: int = 2000, seed: int = 42) -> dict:
    """Compare method A vs B on the same samples (a[i] and b[i] paired).

    Returns mean difference, bootstrap 95% CI, Wilcoxon signed-rank p-value
    (NaN when undefined, e.g. all differences zero or n < 2) and paired effect
    size d_z. Needs >= 2 pairs for inference.
    """
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if a.shape != b.shape:
        raise ValueError("paired samples must have the same length")
    ok = np.isfinite(a) & np.isfinite(b)
    d = (a - b)[ok]
    n = int(d.size)
    out = {"n_pairs": n, "mean_diff": float("nan"), "ci95_low": float("nan"),
           "ci95_high": float("nan"), "wilcoxon_p": float("nan"), "cohens_dz": float("nan")}
    if n == 0:
        return out
    out["mean_diff"] = float(d.mean())
    if n < 2:
        return out
    rng = np.random.default_rng(seed)
    boots = rng.choice(d, size=(n_boot, n), replace=True).mean(axis=1)
    out["ci95_low"], out["ci95_high"] = (float(x) for x in np.percentile(boots, [2.5, 97.5]))
    sd = d.std(ddof=1)
    out["cohens_dz"] = float(d.mean() / sd) if sd > 0 else float("nan")
    if np.any(d != 0):
        try:
            out["wilcoxon_p"] = float(stats.wilcoxon(d).pvalue)
        except ValueError:
            pass
    return out
