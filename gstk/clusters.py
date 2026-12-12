"""Transmission clusters from pairwise SNP distances."""
from __future__ import annotations

import numpy as np
import pandas as pd

DEFAULT_THRESHOLD = 12


def pairwise_snps(sequences: dict[str, str]) -> tuple[list[str], np.ndarray]:
    """SNP distance between every pair, ignoring positions that are ambiguous.

    Ambiguous bases are excluded pairwise rather than globally: dropping every
    column that any sample calls N throws away most of a real batch.
    """
    names = sorted(sequences)
    if not names:
        return [], np.zeros((0, 0), dtype=int)
    lengths = {len(sequences[n]) for n in names}
    if len(lengths) > 1:
        raise ValueError("sequences are not aligned to the same length")

    arr = np.array([list(sequences[n].upper()) for n in names])
    known = np.isin(arr, list("ACGT"))
    n = len(names)
    d = np.zeros((n, n), dtype=int)
    for i in range(n):
        comparable = known[i] & known
        diff = (arr[i] != arr) & comparable
        d[i] = diff.sum(axis=1)
    return names, d


def single_linkage(d: np.ndarray, threshold: int = DEFAULT_THRESHOLD) -> list[int]:
    """Connected components over pairs within `threshold` SNPs."""
    n = d.shape[0]
    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i in range(n):
        for j in range(i + 1, n):
            if d[i, j] <= threshold:
                ri, rj = find(i), find(j)
                if ri != rj:
                    parent[ri] = rj
    labels, seen = [], {}
    for i in range(n):
        labels.append(seen.setdefault(find(i), len(seen)))
    return labels


def cluster_table(sequences: dict[str, str],
                  threshold: int = DEFAULT_THRESHOLD) -> pd.DataFrame:
    """One row per sample: its cluster, that cluster's size, its nearest neighbour."""
    names, d = pairwise_snps(sequences)
    if not names:
        return pd.DataFrame(columns=["sample_id", "cluster", "cluster_size",
                                     "nearest_sample", "nearest_snps"])
    labels = single_linkage(d, threshold)
    sizes = np.bincount(labels)
    rows = []
    for i, name in enumerate(names):
        others = [j for j in range(len(names)) if j != i]
        if others:
            nearest = min(others, key=lambda j: d[i, j])
            near_name, near_d = names[nearest], int(d[i, nearest])
        else:
            near_name, near_d = "", 0
        rows.append({
            "sample_id": name,
            "cluster": f"C{labels[i]:02d}" if sizes[labels[i]] >= 2 else "singleton",
            "cluster_size": int(sizes[labels[i]]),
            "nearest_sample": near_name,
            "nearest_snps": near_d,
        })
    return pd.DataFrame(rows)
