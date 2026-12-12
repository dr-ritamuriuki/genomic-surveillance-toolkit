"""Variant frequencies with an interval, because a bare percentage misleads.

Three samples out of five is 60%, and so is 600 out of 1000. Reporting both as
"60%" invites a conclusion the first number cannot support, so every frequency
here carries a Wilson score interval and the denominator it came from.
"""
from __future__ import annotations

import math

import pandas as pd

Z_95 = 1.959963984540054


def wilson_interval(successes: int, total: int, z: float = Z_95) -> tuple[float, float]:
    """Wilson score interval. Behaves sensibly at 0, at 1, and at small n."""
    if total <= 0:
        return (0.0, 0.0)
    if successes < 0 or successes > total:
        raise ValueError("successes must lie between 0 and total")
    p = successes / total
    denom = 1.0 + z * z / total
    centre = (p + z * z / (2 * total)) / denom
    half = (z / denom) * math.sqrt(p * (1 - p) / total + z * z / (4 * total * total))
    return (max(0.0, centre - half), min(1.0, centre + half))


def variant_frequencies(calls: pd.DataFrame, by: str = "lineage",
                        min_total: int = 10) -> pd.DataFrame:
    """Frequency of each category among passing samples, with 95% intervals.

    Categories below `min_total` are kept but flagged: a surveillance report
    that silently drops rare lineages hides exactly what it exists to find.
    """
    if by not in calls.columns:
        raise ValueError(f"no column {by!r} to group by")
    total = len(calls)
    rows = []
    for value, group in calls.groupby(by, dropna=False):
        n = len(group)
        lo, hi = wilson_interval(n, total)
        rows.append({
            by: value, "n": n, "total": total,
            "frequency": n / total if total else 0.0,
            "ci_low": lo, "ci_high": hi,
            "precision_warning": total < min_total,
        })
    out = pd.DataFrame(rows).sort_values("n", ascending=False).reset_index(drop=True)
    return out
