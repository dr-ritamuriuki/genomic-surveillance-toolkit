#!/usr/bin/env python3
"""Reproduce the figures and results.json in the README.

    python scripts/make_figures.py
"""
from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from simulate_batch import simulate

from gstk.lineage import load_marker_panel
from gstk.report import build_report

OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)
TEAL, BLUE, CORAL, PURPLE = "#0a8f80", "#3a63d0", "#e0562f", "#8b4bb5"
INK, MUTED, GRID = "#1a1a1a", "#5a5a5a", "#e6e6e6"

plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 150, "savefig.bbox": "tight",
    "font.size": 9.5, "font.family": "DejaVu Sans",
    "axes.edgecolor": GRID, "text.color": INK, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "legend.frameon": False, "figure.facecolor": "white", "axes.facecolor": "white",
})


def load_batch(d: Path):
    samples = pd.read_csv(d / "samples.csv")
    mutations = json.loads((d / "mutations.json").read_text())
    panel = load_marker_panel(d / "marker_panel.json")
    seqs, name = {}, None
    for line in (d / "consensus.fasta").read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
            seqs[name] = ""
        elif line:
            seqs[name] += line
    truth = pd.read_csv(d / "truth.csv").set_index("sample_id")["true_lineage"]
    return samples, mutations, seqs, panel, truth


def fig_qc(report, path):
    """Why submissions were turned away."""
    failed = report["tables"]["failed"]
    counts = {}
    for reasons in failed["qc_reasons"]:
        for r in reasons.split("; "):
            counts[r] = counts.get(r, 0) + 1
    items = sorted(counts.items(), key=lambda kv: kv[1])
    fig, ax = plt.subplots(figsize=(6.6, 2.9))
    y = np.arange(len(items))
    ax.barh(y, [v for _, v in items], color=CORAL, height=0.6, zorder=3)
    for yi, (_, v) in zip(y, items):
        ax.annotate(str(v), (v, yi), xytext=(5, 0), textcoords="offset points",
                    va="center", fontsize=9, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels([k for k, _ in items], fontsize=9)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("samples failing this gate")
    ax.set_title(f"{report['samples_failed_qc']} of {report['samples_submitted']} "
                 "submissions did not reach reportable quality",
                 loc="left", fontsize=10.5, fontweight="bold", pad=10)
    fig.savefig(path)
    plt.close(fig)


def fig_frequencies(report, path):
    """Lineage frequencies with the uncertainty the denominator allows."""
    f = report["tables"]["frequencies"]
    f = f[f["lineage"] != "unassigned"].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(6.2, 3.2))
    y = np.arange(len(f))[::-1]
    ax.barh(y, f["frequency"], color=TEAL, height=0.55, zorder=3)
    ax.errorbar(f["frequency"], y,
                xerr=[f["frequency"] - f["ci_low"], f["ci_high"] - f["frequency"]],
                fmt="none", ecolor=INK, elinewidth=1.2, capsize=4, zorder=4)
    for yi, row in zip(y, f.itertuples()):
        ax.annotate(f"{row.frequency:.0%}  (n={row.n})", (row.ci_high, yi),
                    xytext=(8, 0), textcoords="offset points", va="center",
                    fontsize=8.5, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels(f["lineage"])
    ax.set_xlim(0, 1.0)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("share of reportable samples (95% Wilson interval)")
    ax.set_title(f"Lineage mix across {report['samples_passing_qc']} reportable samples",
                 loc="left", fontsize=10.5, fontweight="bold", pad=10)
    fig.savefig(path)
    plt.close(fig)


def fig_interval_width(path):
    """Why the interval matters more than the percentage."""
    ns = np.array([5, 10, 20, 40, 80, 160, 320, 640])
    from gstk.frequency import wilson_interval
    widths = [wilson_interval(round(0.6 * n), int(n)) for n in ns]
    w = [hi - lo for lo, hi in widths]
    fig, ax = plt.subplots(figsize=(5.6, 3.0))
    ax.plot(ns, w, color=BLUE, linewidth=2, marker="o", markersize=5,
            markeredgecolor="white", markeredgewidth=1.2, zorder=3)
    for n, wi in zip(ns, w):
        if n in (5, 40, 640):
            ax.annotate(f"±{wi/2:.0%}", (n, wi), xytext=(0, 9),
                        textcoords="offset points", ha="center", fontsize=8.5, color=INK)
    ax.set_xscale("log")
    ax.set_xticks(ns)
    ax.set_xticklabels([str(int(n)) for n in ns])
    ax.set_xlabel("samples behind the estimate")
    ax.set_ylabel("width of the 95% interval")
    ax.set_ylim(0, max(w) * 1.25)
    ax.set_title("A 60% frequency means different things at n=5 and n=640",
                 loc="left", fontsize=10.5, fontweight="bold", pad=10)
    fig.savefig(path)
    plt.close(fig)


def main() -> int:
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        simulate(d, seed=11, n=60)
        samples, mutations, seqs, panel, _ = load_batch(d)
        report = build_report(samples, mutations, seqs, panel, report_date="2026-11-30")

        fig_qc(report, OUT / "fig1_qc_failures.png")
        fig_frequencies(report, OUT / "fig2_lineage_frequencies.png")
        fig_interval_width(OUT / "fig3_interval_width.png")

        # Accuracy of the calls the pipeline was willing to make, over several batches.
        runs = []
        for seed in (11, 23, 37, 51, 73):
            dd = d / f"s{seed}"
            simulate(dd, seed=seed, n=60)
            s, m, q, p, t = load_batch(dd)
            r = build_report(s, m, q, p)
            called = r["tables"]["lineages"]
            called = called[called["lineage"] != "unassigned"].copy()
            called["truth"] = called["sample_id"].map(t)
            runs.append({
                "seed": seed,
                "submitted": r["samples_submitted"],
                "passing_qc": r["samples_passing_qc"],
                "called": len(called),
                "unassigned": r["lineages_unassigned"],
                "accuracy_of_calls": round(float((called["lineage"] == called["truth"]).mean()), 3),
                "clusters": r["n_clusters"],
            })

    df = pd.DataFrame(runs)
    summary = {
        "batches": len(runs),
        "mean_passing_qc": round(float(df["passing_qc"].mean()), 1),
        "mean_called": round(float(df["called"].mean()), 1),
        "mean_unassigned": round(float(df["unassigned"].mean()), 1),
        "accuracy_of_calls_mean": round(float(df["accuracy_of_calls"].mean()), 3),
        "accuracy_of_calls_min": round(float(df["accuracy_of_calls"].min()), 3),
        "per_batch": runs,
    }
    (ROOT / "results.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k: v for k, v in summary.items() if k != "per_batch"}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
