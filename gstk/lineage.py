"""Lineage assignment from a panel of marker mutations.

A deliberately simple, auditable scheme: each lineage is defined by a set of
marker mutations, and a sample is assigned the lineage whose markers it carries
most completely. Real deployments use Pangolin or Nextclade; this module exists
so the rest of the pipeline can be exercised, and so the assignment logic is
visible rather than hidden behind a model.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

MIN_SUPPORT = 0.70          # fraction of a lineage's markers that must be present
MIN_MARGIN = 0.10           # how far ahead of the runner-up the call must be


def load_marker_panel(path: str | Path) -> dict[str, list[str]]:
    """Read {lineage: [mutations]} from JSON, checking it is usable."""
    panel = json.loads(Path(path).read_text())
    if not panel:
        raise ValueError("marker panel is empty")
    for lineage, markers in panel.items():
        if not markers:
            raise ValueError(f"lineage {lineage!r} has no markers")
        if len(set(markers)) != len(markers):
            raise ValueError(f"lineage {lineage!r} lists a marker twice")
    return panel


def _score(sample_mutations: set[str], markers: list[str]) -> float:
    return sum(1 for m in markers if m in sample_mutations) / len(markers)


def assign_lineages(mutations: dict[str, list[str]],
                    panel: dict[str, list[str]],
                    min_support: float = MIN_SUPPORT,
                    min_margin: float = MIN_MARGIN) -> pd.DataFrame:
    """Assign a lineage per sample, or "unassigned" where the evidence is thin.

    Two ways to stay unassigned: no lineage reaches `min_support`, or the best
    two are within `min_margin` of each other. The second matters. Calling a
    coin-flip between two lineages is worse than reporting an unassigned sample,
    because the report will be read as if the call were certain.
    """
    rows = []
    for sample, muts in mutations.items():
        present = set(muts)
        scored = sorted(((lin, _score(present, mk)) for lin, mk in panel.items()),
                        key=lambda kv: -kv[1])
        best, best_score = scored[0]
        runner_up = scored[1][1] if len(scored) > 1 else 0.0
        margin = best_score - runner_up

        if best_score < min_support:
            call, note = "unassigned", f"best support {best_score:.0%} below threshold"
        elif margin < min_margin:
            call, note = "unassigned", (
                f"{best} and {scored[1][0]} within {margin:.0%} of each other")
        else:
            call, note = best, ""
        rows.append({"sample_id": sample, "lineage": call,
                     "support": round(best_score, 3), "margin": round(margin, 3),
                     "n_mutations": len(present), "note": note})
    return pd.DataFrame(rows)
