"""Assembling the pieces into one weekly surveillance report."""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from .clusters import DEFAULT_THRESHOLD, cluster_table
from .frequency import variant_frequencies
from .lineage import assign_lineages
from .qc import apply_gates


def build_report(samples: pd.DataFrame, mutations: dict[str, list[str]],
                 sequences: dict[str, str], panel: dict[str, list[str]],
                 threshold: int = DEFAULT_THRESHOLD,
                 report_date: str | None = None) -> dict:
    """Run the whole pipeline and return the report as a dictionary.

    Samples that fail QC are excluded from every downstream number, and the
    report says how many were excluded and why. A report that quietly drops
    them looks cleaner and tells the reader less.
    """
    passing, failing = apply_gates(samples)
    keep = set(passing["sample_id"])

    lineages = assign_lineages({k: v for k, v in mutations.items() if k in keep}, panel)
    freqs = variant_frequencies(lineages, by="lineage")
    clusters = cluster_table({k: v for k, v in sequences.items() if k in keep}, threshold)

    clustered = clusters[clusters["cluster"] != "singleton"]
    unassigned = int((lineages["lineage"] == "unassigned").sum())

    return {
        "report_date": report_date or datetime.now(timezone.utc).date().isoformat(),
        "samples_submitted": len(samples),
        "samples_passing_qc": len(passing),
        "samples_failed_qc": len(failing),
        "qc_failure_reasons": (
            failing["qc_reasons"].value_counts().to_dict() if len(failing) else {}),
        "lineages_called": int(len(lineages) - unassigned),
        "lineages_unassigned": unassigned,
        "dominant_lineage": (
            freqs.loc[0, "lineage"] if len(freqs) and freqs.loc[0, "lineage"] != "unassigned"
            else None),
        "lineage_frequencies": freqs.to_dict(orient="records"),
        "snp_threshold": threshold,
        "n_clusters": int(clustered["cluster"].nunique()),
        "samples_in_clusters": len(clustered),
        "largest_cluster_size": int(clusters["cluster_size"].max()) if len(clusters) else 0,
        "tables": {"qc": passing, "failed": failing,
                   "lineages": lineages, "clusters": clusters, "frequencies": freqs},
    }


def write_report(report: dict, outdir: str | Path) -> Path:
    """Write the summary as JSON and each table as CSV."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    tables = report.pop("tables", {})
    for name, df in tables.items():
        df.to_csv(out / f"{name}.csv", index=False)
    (out / "summary.json").write_text(json.dumps(report, indent=2, default=str) + "\n")
    report["tables"] = tables
    return out
