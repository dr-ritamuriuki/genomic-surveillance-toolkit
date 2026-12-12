import json
import sys
from pathlib import Path

import pandas as pd
import pytest

from gstk.lineage import load_marker_panel
from gstk.report import build_report, write_report

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from simulate_batch import simulate


@pytest.fixture(scope="module")
def batch(tmp_path_factory):
    d = tmp_path_factory.mktemp("batch")
    simulate(d, seed=11, n=60)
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


def test_the_pipeline_produces_a_whole_report(batch):
    samples, mutations, seqs, panel, _ = batch
    r = build_report(samples, mutations, seqs, panel)
    assert r["samples_submitted"] == 60
    assert r["samples_passing_qc"] + r["samples_failed_qc"] == 60
    assert r["samples_passing_qc"] > 0
    assert set(r["tables"]) == {"qc", "failed", "lineages", "clusters", "frequencies"}


def test_failed_samples_are_excluded_but_counted(batch):
    """A report that silently drops bad samples looks cleaner and says less."""
    samples, mutations, seqs, panel, _ = batch
    r = build_report(samples, mutations, seqs, panel)
    assert r["samples_failed_qc"] > 0
    assert r["qc_failure_reasons"]
    assert len(r["tables"]["lineages"]) == r["samples_passing_qc"]
    assert len(r["tables"]["clusters"]) == r["samples_passing_qc"]


def test_every_lineage_call_is_correct(batch):
    """Unassigned is allowed; a wrong call is not."""
    samples, mutations, seqs, panel, truth = batch
    r = build_report(samples, mutations, seqs, panel)
    called = r["tables"]["lineages"]
    called = called[called["lineage"] != "unassigned"].copy()
    called["truth"] = called["sample_id"].map(truth)
    assert len(called) > 10
    assert (called["lineage"] == called["truth"]).all()


def test_frequencies_cover_every_passing_sample(batch):
    samples, mutations, seqs, panel, _ = batch
    r = build_report(samples, mutations, seqs, panel)
    assert r["tables"]["frequencies"]["n"].sum() == r["samples_passing_qc"]


def test_report_is_written_to_disk(batch, tmp_path):
    samples, mutations, seqs, panel, _ = batch
    r = build_report(samples, mutations, seqs, panel)
    out = write_report(r, tmp_path / "report")
    assert (out / "summary.json").exists()
    for name in ("qc", "failed", "lineages", "clusters", "frequencies"):
        assert (out / f"{name}.csv").exists()
    assert json.loads((out / "summary.json").read_text())["samples_submitted"] == 60


def test_the_same_seed_gives_the_same_batch(tmp_path):
    simulate(tmp_path / "a", seed=5, n=20)
    simulate(tmp_path / "b", seed=5, n=20)
    for f in ("samples.csv", "mutations.json", "consensus.fasta"):
        assert (tmp_path / "a" / f).read_bytes() == (tmp_path / "b" / f).read_bytes()
