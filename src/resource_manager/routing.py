"""Resource monitoring and FAST_PATH / HEAVY_ENSEMBLE routing.

Routing is justified only if both paths are actually exercised and measured.
``route_contigs`` returns an explicit route per contig; ``ResourceMonitor``
records wall time and peak memory from the real run (never typed in).
"""
from __future__ import annotations

import resource
import time
import tracemalloc
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

FAST, HEAVY = "FAST_PATH", "HEAVY_ENSEMBLE"


@dataclass
class ResourceMonitor:
    """Context manager: ``with ResourceMonitor() as m: ...`` then m.runtime_seconds,
    m.peak_python_mb (tracemalloc) and m.peak_rss_mb (process high-water mark)."""

    runtime_seconds: float = float("nan")
    peak_python_mb: float = float("nan")
    peak_rss_mb: float = float("nan")
    _t0: float = field(default=0.0, repr=False)
    _was_tracing: bool = field(default=False, repr=False)

    def __enter__(self):
        self._was_tracing = tracemalloc.is_tracing()
        if not self._was_tracing:
            tracemalloc.start()
        else:
            tracemalloc.reset_peak()
        self._t0 = time.perf_counter()
        return self

    def __exit__(self, *exc):
        self.runtime_seconds = time.perf_counter() - self._t0
        _, peak = tracemalloc.get_traced_memory()
        self.peak_python_mb = peak / 1e6
        if not self._was_tracing:
            tracemalloc.stop()
        # ru_maxrss is KiB on Linux, bytes on macOS
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        self.peak_rss_mb = rss / 1024 if rss < 2**40 and _is_linux() else rss / 1e6
        return False

    def as_dict(self) -> dict:
        return {"runtime_seconds": self.runtime_seconds, "peak_python_mb": self.peak_python_mb,
                "peak_rss_mb": self.peak_rss_mb}


def _is_linux() -> bool:
    import sys
    return sys.platform.startswith("linux")


def route_contigs(tiers, memory_budget_mb: float, heavy_cost_mb_per_contig: float = 0.05) -> pd.DataFrame:
    """Send HIGH-confidence contigs down FAST_PATH (keep the vote, no refinement)
    and MEDIUM/LOW to HEAVY_ENSEMBLE, up to the memory budget. Contigs that
    would exceed the budget are *deferred to FAST_PATH and flagged*, never
    dropped. Every contig gets exactly one route.
    """
    if memory_budget_mb <= 0 or heavy_cost_mb_per_contig <= 0:
        raise ValueError("memory budget and per-contig cost must be positive")
    tiers = pd.Series(np.asarray(tiers, dtype=object))
    wants_heavy = tiers.ne("HIGH").to_numpy()
    capacity = int(memory_budget_mb / heavy_cost_mb_per_contig + 1e-9)  # tolerate float error
    heavy_rank = np.cumsum(wants_heavy)
    heavy = wants_heavy & (heavy_rank <= capacity)
    route = np.where(heavy, HEAVY, FAST)
    return pd.DataFrame({"route": route, "deferred_by_budget": wants_heavy & ~heavy})
