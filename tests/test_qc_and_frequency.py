import pandas as pd
import pytest

from gstk.frequency import variant_frequencies, wilson_interval
from gstk.qc import apply_gates, qc_table


def _samples(**over):
    base = {"sample_id": ["S1"], "genome_coverage": [0.97], "median_depth": [120],
            "ambiguous_fraction": [0.01], "mapped_reads": [400_000],
            "control_failed": [False]}
    base.update({k: [v] for k, v in over.items()})
    return pd.DataFrame(base)


def test_a_clean_sample_passes():
    out = qc_table(_samples())
    assert out.loc[0, "qc_status"] == "pass" and out.loc[0, "qc_reasons"] == ""


@pytest.mark.parametrize("field,value,fragment", [
    ("genome_coverage", 0.5, "90%"),
    ("median_depth", 10, "30x"),
    ("ambiguous_fraction", 0.4, "ambiguous"),
    ("mapped_reads", 1000, "50,000"),
    ("control_failed", True, "negative control"),
])
def test_each_gate_fires(field, value, fragment):
    out = qc_table(_samples(**{field: value}))
    assert out.loc[0, "qc_status"] == "fail"
    assert fragment in out.loc[0, "qc_reasons"]


def test_a_sample_can_fail_more_than_one_gate():
    out = qc_table(_samples(genome_coverage=0.2, median_depth=5))
    assert out.loc[0, "qc_reasons"].count(";") == 1


def test_missing_columns_are_named():
    with pytest.raises(ValueError, match="median_depth"):
        qc_table(pd.DataFrame({"sample_id": ["S1"], "genome_coverage": [0.9],
                               "ambiguous_fraction": [0.0], "mapped_reads": [1]}))


def test_apply_gates_splits_the_batch():
    df = pd.concat([_samples(sample_id="good"),
                    _samples(sample_id="bad", median_depth=2)], ignore_index=True)
    passing, failing = apply_gates(df)
    assert list(passing["sample_id"]) == ["good"]
    assert list(failing["sample_id"]) == ["bad"]


def test_wilson_widens_as_the_denominator_shrinks():
    """60% of 5 and 60% of 1000 are the same number and not the same evidence."""
    small = wilson_interval(3, 5)
    large = wilson_interval(600, 1000)
    assert (small[1] - small[0]) > (large[1] - large[0]) * 5


def test_wilson_stays_inside_zero_and_one():
    assert wilson_interval(0, 20)[0] == 0.0
    assert wilson_interval(20, 20)[1] == 1.0
    assert wilson_interval(0, 0) == (0.0, 0.0)


def test_wilson_rejects_impossible_counts():
    with pytest.raises(ValueError):
        wilson_interval(5, 3)


def test_frequencies_sum_to_one_and_carry_intervals():
    calls = pd.DataFrame({"lineage": ["A"] * 6 + ["B"] * 4})
    out = variant_frequencies(calls)
    assert out["frequency"].sum() == pytest.approx(1.0)
    assert (out["ci_low"] <= out["frequency"]).all()
    assert (out["frequency"] <= out["ci_high"]).all()


def test_small_batches_are_flagged_not_hidden():
    out = variant_frequencies(pd.DataFrame({"lineage": ["A", "B"]}), min_total=10)
    assert out["precision_warning"].all()
