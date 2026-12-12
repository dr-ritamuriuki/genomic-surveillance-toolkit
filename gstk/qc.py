"""Quality gates applied to every submission before it reaches a report.

A surveillance report is only as good as the sequences behind it. These gates
are the ones that matter in practice: too little genome recovered, too few
reads behind the consensus, or too much ambiguity to call a lineage.
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import pandas as pd


@dataclass(frozen=True)
class Gate:
    name: str
    reason: str
    test: Callable[[pd.Series], bool]   # True means the sample FAILS this gate


QC_GATES: tuple[Gate, ...] = (
    Gate("low_coverage_breadth", "less than 90% of the genome recovered",
         lambda r: r["genome_coverage"] < 0.90),
    Gate("low_depth", "median depth below 30x",
         lambda r: r["median_depth"] < 30),
    Gate("excess_ambiguity", "more than 5% ambiguous bases",
         lambda r: r["ambiguous_fraction"] > 0.05),
    Gate("few_reads", "fewer than 50,000 mapped reads",
         lambda r: r["mapped_reads"] < 50_000),
    Gate("negative_control_contaminated", "negative control for this run was positive",
         lambda r: bool(r.get("control_failed", False))),
)


def qc_table(samples: pd.DataFrame) -> pd.DataFrame:
    """Add a pass/fail column and the reasons, one row per sample."""
    required = {"sample_id", "genome_coverage", "median_depth",
                "ambiguous_fraction", "mapped_reads"}
    missing = required - set(samples.columns)
    if missing:
        raise ValueError(f"missing columns: {', '.join(sorted(missing))}")

    reasons, status = [], []
    for _, row in samples.iterrows():
        failed = [g.reason for g in QC_GATES if g.test(row)]
        reasons.append("; ".join(failed))
        status.append("fail" if failed else "pass")
    out = samples.copy()
    out["qc_status"] = status
    out["qc_reasons"] = reasons
    return out


def apply_gates(samples: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Split a batch into the samples that may be reported and those that may not."""
    table = qc_table(samples)
    passing = table[table["qc_status"] == "pass"].reset_index(drop=True)
    failing = table[table["qc_status"] == "fail"].reset_index(drop=True)
    return passing, failing
