"""Reference-based evaluation of binning results.

These are *ground-truth* metrics for simulated / mock data where every contig's
source genome is known. For real data use CheckM2 / GUNC (see workflow/Snakefile);
reference-based completeness here is computed from contig base pairs, not marker
genes, and must not be reported as CheckM2 completeness.
"""
from __future__ import annotations

from typing import Mapping, Optional

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

HQ = (0.90, 0.05)  # completeness >=, contamination <=
MQ = (0.50, 0.10)  # completeness >=, contamination <


def _as_series(x, index=None) -> pd.Series:
    return x if isinstance(x, pd.Series) else pd.Series(list(x), index=index)


def dominant_genome(labels: pd.Series, genome: pd.Series, length: pd.Series) -> pd.Series:
    """Map each label to the genome that contributes the most base pairs."""
    m = labels.notna() & genome.notna()
    if not m.any():
        return pd.Series(dtype=object)
    tbl = pd.DataFrame({"bin": labels[m].to_numpy(), "genome": genome[m].to_numpy(),
                        "bp": pd.to_numeric(length[m]).to_numpy(dtype=float)})
    bp = tbl.groupby(["bin", "genome"], as_index=False)["bp"].sum()
    # sort by (bin, -bp, genome) so ties resolve deterministically
    best = bp.sort_values(["bin", "bp", "genome"], ascending=[True, False, True]).drop_duplicates("bin")
    return best.set_index("bin")["genome"]


def contig_correct(labels, genome, length) -> pd.Series:
    """True/False per assigned contig (assigned bin's dominant genome == truth);
    NaN for unassigned contigs or contigs without a known source genome."""
    labels, genome, length = map(_as_series, (labels, genome, length))
    dom = dominant_genome(labels, genome, length)
    mapped = labels.map(dom)
    out = pd.Series(np.nan, index=labels.index, dtype=float)
    ok = labels.notna() & genome.notna()
    out[ok] = (mapped[ok] == genome[ok]).astype(float)
    return out


def bin_quality(labels, genome, length) -> pd.DataFrame:
    """Per-bin reference completeness / contamination (base-pair based)."""
    labels, genome, length = map(_as_series, (labels, genome, length))
    m = labels.notna() & genome.notna()
    if not m.any():
        return pd.DataFrame(columns=["bin", "genome", "completeness", "contamination", "size_bp", "tier"])
    total = length[genome.notna()].groupby(genome[genome.notna()]).sum()
    dom = dominant_genome(labels, genome, length)
    rows = []
    for b, g in dom.items():
        in_bin = m & (labels == b)
        size = float(length[in_bin].sum())
        own = float(length[in_bin & (genome == g)].sum())
        comp = own / float(total[g]) if total[g] > 0 else 0.0
        cont = (size - own) / size if size > 0 else 0.0
        tier = "HQ" if comp >= HQ[0] and cont <= HQ[1] else "MQ" if comp >= MQ[0] and cont < MQ[1] else "low"
        rows.append((b, g, comp, cont, size, tier))
    return pd.DataFrame(rows, columns=["bin", "genome", "completeness", "contamination", "size_bp", "tier"])


def assignment_metrics(labels, genome, length) -> dict:
    """Contig-level precision / recall / F1 (bp-weighted and count), ARI, NMI,
    MAG quality counts and genome recovery. Unassigned contigs are *not*
    scored as correct (recall penalises them) and are excluded from ARI/NMI."""
    labels, genome, length = map(_as_series, (labels, genome, length))
    if not (len(labels) == len(genome) == len(length)):
        raise ValueError("labels, genome and length must have equal length")
    known = genome.notna()
    n_known = int(known.sum())
    correct = contig_correct(labels, genome, length)
    assigned = labels.notna() & known
    n_assigned = int(assigned.sum())
    n_correct = int((correct == 1).sum())
    bp_assigned = float(length[assigned].sum())
    bp_correct = float(length[correct == 1].sum())
    bp_known = float(length[known].sum())

    def safe(a, b):
        return float(a / b) if b > 0 else float("nan")

    prec, rec = safe(n_correct, n_assigned), safe(n_correct, n_known)
    f1 = safe(2 * prec * rec, prec + rec) if np.isfinite(prec) and np.isfinite(rec) else float("nan")
    bprec, brec = safe(bp_correct, bp_assigned), safe(bp_correct, bp_known)
    bf1 = safe(2 * bprec * brec, bprec + brec) if np.isfinite(bprec) and np.isfinite(brec) else float("nan")

    ari = nmi = float("nan")
    if n_assigned >= 2 and genome[assigned].nunique() >= 1 and labels[assigned].nunique() >= 1:
        ari = float(adjusted_rand_score(genome[assigned], labels[assigned]))
        nmi = float(normalized_mutual_info_score(genome[assigned], labels[assigned]))

    q = bin_quality(labels, genome, length)
    hq, mq = int((q["tier"] == "HQ").sum()), int((q["tier"] == "MQ").sum())
    recovered = q.loc[q["tier"].isin(["HQ", "MQ"]), "genome"].nunique() if len(q) else 0
    n_genomes = int(genome.nunique())
    return {
        "n_contigs": int(len(labels)),
        "n_with_truth": n_known,
        "n_assigned": n_assigned,
        "assigned_fraction": safe(n_assigned, n_known),
        "precision": prec, "recall": rec, "f1": f1,
        "precision_bp": bprec, "recall_bp": brec, "f1_bp": bf1,
        "ARI": ari, "NMI": nmi,
        "n_bins": int(labels.nunique()),
        "HQ_MAGs": hq, "MQ_MAGs": mq,
        "mean_completeness": float(q["completeness"].mean()) if len(q) else float("nan"),
        "mean_contamination": float(q["contamination"].mean()) if len(q) else float("nan"),
        "genomes_recovered": int(recovered),
        "genome_recovery_rate": safe(recovered, n_genomes),
    }
