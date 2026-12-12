import json

import pytest

from gstk.clusters import cluster_table, pairwise_snps, single_linkage
from gstk.lineage import assign_lineages, load_marker_panel

PANEL = {"L.1": ["A1T", "C2G", "G3A", "T4C"],
         "L.2": ["A9T", "C8G", "G7A", "T6C"]}


def test_a_full_marker_set_is_called():
    out = assign_lineages({"S1": PANEL["L.1"]}, PANEL)
    assert out.loc[0, "lineage"] == "L.1" and out.loc[0, "support"] == 1.0


def test_thin_evidence_stays_unassigned():
    out = assign_lineages({"S1": ["A1T"]}, PANEL)
    assert out.loc[0, "lineage"] == "unassigned"
    assert "below threshold" in out.loc[0, "note"]


def test_a_tie_between_two_lineages_stays_unassigned():
    """Calling a coin flip is worse than reporting nothing."""
    ambiguous = {"S1": ["A1T", "C2G", "G3A", "A9T", "C8G", "G7A"]}
    out = assign_lineages(ambiguous, PANEL)
    assert out.loc[0, "lineage"] == "unassigned"
    assert "within" in out.loc[0, "note"]


def test_unrelated_mutations_do_not_create_a_call():
    out = assign_lineages({"S1": ["Z99Z", "Y88Y"]}, PANEL)
    assert out.loc[0, "lineage"] == "unassigned"


def test_panel_loading_rejects_broken_panels(tmp_path):
    p = tmp_path / "panel.json"
    p.write_text(json.dumps({}))
    with pytest.raises(ValueError, match="empty"):
        load_marker_panel(p)
    p.write_text(json.dumps({"L.1": []}))
    with pytest.raises(ValueError, match="no markers"):
        load_marker_panel(p)
    p.write_text(json.dumps({"L.1": ["A1T", "A1T"]}))
    with pytest.raises(ValueError, match="twice"):
        load_marker_panel(p)


def test_snp_distance_counts_differences():
    names, d = pairwise_snps({"a": "ACGT", "b": "ACGA"})
    assert names == ["a", "b"] and d[0, 1] == 1


def test_ambiguous_positions_are_excluded_pairwise():
    """An N is unknown, not a mismatch."""
    _, d = pairwise_snps({"a": "ACGT", "b": "ACGN"})
    assert d[0, 1] == 0


def test_unaligned_sequences_are_rejected():
    with pytest.raises(ValueError, match="aligned"):
        pairwise_snps({"a": "ACGT", "b": "ACG"})


def test_single_linkage_joins_a_chain():
    import numpy as np
    d = np.array([[0, 5, 30], [5, 0, 26], [30, 26, 0]])
    assert len(set(single_linkage(d, 12))) == 2


def test_cluster_table_marks_singletons_and_neighbours():
    seqs = {"a": "ACGTACGT", "b": "ACGTACGT", "c": "TGCATGCA"}
    out = cluster_table(seqs, threshold=2).set_index("sample_id")
    assert out.loc["a", "cluster"] == out.loc["b", "cluster"] != "singleton"
    assert out.loc["c", "cluster"] == "singleton"
    assert out.loc["a", "nearest_snps"] == 0


def test_an_empty_batch_gives_an_empty_table():
    assert len(cluster_table({})) == 0
