#!/usr/bin/env python3
"""Generate a synthetic weekly submission batch.

Stands in for the reference-laboratory submissions the toolkit is built for.
Nothing here is real surveillance data.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

GENOME = 1500
BASES = np.array(list("ACGT"))

PANEL = {
    "L.1": ["C241T", "A1163G", "G4181T", "C6402T", "T7124C"],
    "L.2": ["C241T", "G210T", "C3037T", "A11201G", "C21618G"],
    "L.3": ["C241T", "T19839C", "G22813T", "C23664T", "A27259C"],
    "L.4": ["C241T", "C3037T", "G8393A", "C10029T", "C12789T", "A18492G"],
}


def simulate(outdir: Path, seed: int = 11, n: int = 60) -> None:
    rng = np.random.default_rng(seed)
    outdir.mkdir(parents=True, exist_ok=True)

    lineages = list(PANEL)
    weights = np.array([0.46, 0.27, 0.18, 0.09])
    assigned = rng.choice(lineages, size=n, p=weights)

    root = rng.choice(BASES, size=GENOME)
    founders = {lin: root.copy() for lin in lineages}
    for lin in lineages:
        for p in rng.choice(GENOME, size=int(rng.integers(30, 70)), replace=False):
            founders[lin][p] = rng.choice(BASES)

    rows, mutations, sequences = [], {}, {}
    for i in range(n):
        sid = f"KEN-{seed:02d}-{i:03d}"
        lin = assigned[i]

        coverage = float(np.clip(rng.beta(9, 1.1), 0, 1))
        depth = int(rng.gamma(5.0, 28))
        ambiguous = float(np.clip(rng.beta(1.2, 40) + (0.12 if coverage < 0.9 else 0), 0, 1))
        reads = int(rng.lognormal(12.1, 0.8))
        rows.append({"sample_id": sid, "collection_date": f"2026-11-{1 + i % 28:02d}",
                     "genome_coverage": round(coverage, 4),
                     "median_depth": depth,
                     "ambiguous_fraction": round(ambiguous, 4),
                     "mapped_reads": reads,
                     "control_failed": bool(rng.random() < 0.03)})

        # Marker mutations: mostly present, occasionally dropped by poor coverage.
        present = [m for m in PANEL[lin] if rng.random() > (0.08 + 0.5 * (1 - coverage))]
        noise = [f"{rng.choice(BASES)}{int(rng.integers(1, GENOME))}{rng.choice(BASES)}"
                 for _ in range(int(rng.integers(0, 4)))]
        mutations[sid] = present + noise

        s = founders[lin].copy()
        for p in rng.choice(GENOME, size=int(rng.integers(0, 6)), replace=False):
            s[p] = rng.choice(BASES)
        n_amb = int(ambiguous * GENOME)
        if n_amb:
            for p in rng.choice(GENOME, size=n_amb, replace=False):
                s[p] = "N"
        sequences[sid] = "".join(s)

    pd.DataFrame(rows).to_csv(outdir / "samples.csv", index=False)
    (outdir / "mutations.json").write_text(json.dumps(mutations, indent=2) + "\n")
    (outdir / "marker_panel.json").write_text(json.dumps(PANEL, indent=2) + "\n")
    with (outdir / "consensus.fasta").open("w") as fh:
        for sid, seq in sequences.items():
            fh.write(f">{sid}\n")
            for j in range(0, len(seq), 70):
                fh.write(seq[j:j + 70] + "\n")
    truth = pd.DataFrame({"sample_id": list(sequences), "true_lineage": assigned})
    truth.to_csv(outdir / "truth.csv", index=False)


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("-o", "--outdir", type=Path, default=Path("data"))
    p.add_argument("--seed", type=int, default=11)
    p.add_argument("-n", type=int, default=60)
    a = p.parse_args()
    simulate(a.outdir, a.seed, a.n)
    print(f"wrote a batch of {a.n} samples to {a.outdir}")
