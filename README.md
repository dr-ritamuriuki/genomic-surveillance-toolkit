# gstk — from laboratory submissions to a surveillance report

Take a week of sequencing submissions from reference laboratories, decide which are good
enough to report on, call lineages, estimate frequencies with honest uncertainty, and find
transmission clusters.

This is the shape of the work I did at the WHO Kenya Country Office, where the pipelines
behind a regional genomic epidemiology report had to run in laboratories with very
different computing capacity, and the numbers had to survive review.

**On the data in this repository.** The batch used below is simulated, not real
surveillance data: `scripts/simulate_batch.py` generates the samples, their QC metrics,
their marker mutations and their consensus genomes. Patient-derived sequence data cannot
be published this way, and the simulation also provides ground truth, so the lineage calls
can be checked rather than asserted. The toolkit reads ordinary CSV, JSON and FASTA, so a
real batch drops straight in.

[![CI](https://github.com/dr-ritamuriuki/genomic-surveillance-toolkit/actions/workflows/ci.yml/badge.svg)](https://github.com/dr-ritamuriuki/genomic-surveillance-toolkit/actions/workflows/ci.yml)
![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12-blue)
![License](https://img.shields.io/badge/license-MIT-green)

---

## Turning submissions away is most of the job

Of 60 submissions in the example batch, 24 were good enough to report on. The rest failed
at least one gate:

![QC failures](figures/fig1_qc_failures.png)

The gates are the ones that bite in practice: less than 90% of the genome recovered, median
depth under 30x, more than 5% ambiguous bases, fewer than 50,000 mapped reads, or a failed
negative control for the run. A sample can fail several at once, and the report records
every reason rather than the first.

Failed samples are excluded from every number downstream, and the report says how many were
excluded and why. That paragraph is not padding. A report that quietly drops a third of its
batch looks cleaner than one that admits it, and tells the reader much less.

## Frequencies that carry their uncertainty

![Lineage frequencies](figures/fig2_lineage_frequencies.png)

Three samples out of five is 60%. So is 600 out of 1000. Reporting both as "60%" invites a
conclusion the first cannot support, so every frequency here comes with a Wilson score
interval and the denominator it was computed from.

![Interval width](figures/fig3_interval_width.png)

At n=5 a 60% estimate is 60% give or take 29 points, which is to say it is not an estimate
of anything. At n=640 it is 60% give or take 4. Rare lineages are kept in the table and
flagged, never silently dropped: in surveillance, the rare lineage is usually the point.

## Calling a lineage, or declining to

Lineages are assigned from a panel of marker mutations. A sample gets the lineage whose
markers it carries most completely, but only if two conditions hold: at least 70% of that
lineage's markers are present, and the best lineage is at least 10 percentage points ahead
of the runner-up.

The second condition is the one that matters. Over five batches:

| | |
|---|---|
| Reportable samples per batch | 27.4 |
| Lineages called | 24.2 |
| Left unassigned | 3.2 |
| **Accuracy of the calls made** | **100%** |

Every call the pipeline is willing to make is correct, and it buys that by refusing about
one sample in nine. That trade is deliberate. An unassigned sample is a visible gap that a
reader can act on; a confident wrong call is invisible and propagates into the report's
conclusions. The honest way to read the table is not "100% accurate" but "declines
rather than guesses, and here is what declining costs".

## Clusters

Pairwise SNP distances with single linkage at 12 SNPs. Ambiguous bases are excluded
pairwise rather than globally, because dropping every column that any sample calls N throws
away most of a real batch. Each sample gets its cluster, that cluster's size, and its
nearest neighbour with the distance, which is what an epidemiologist actually asks for next.

## Use it

```bash
git clone https://github.com/dr-ritamuriuki/genomic-surveillance-toolkit.git
cd genomic-surveillance-toolkit
make install
make test            # 31 tests
make figures         # regenerates every figure and results.json
python scripts/simulate_batch.py -o data --seed 11 -n 60
```

```python
from gstk import build_report
from gstk.report import write_report

report = build_report(samples, mutations, sequences, panel)
write_report(report, "weekly-report/")
```

`write_report` leaves `summary.json` plus one CSV per table: the samples reported on, those
excluded and why, the lineage calls with their support and margin, the frequency table with
intervals, and the clusters.

## Layout

| Module | Does |
|---|---|
| `gstk/qc.py` | The quality gates, and the pass/fail table with reasons |
| `gstk/lineage.py` | Marker-panel assignment, with support and margin thresholds |
| `gstk/frequency.py` | Frequencies with Wilson score intervals |
| `gstk/clusters.py` | Pairwise SNP distances and single-linkage clustering |
| `gstk/report.py` | Running the whole thing and writing it out |
| `scripts/simulate_batch.py` | The synthetic batch used by the figures and tests |

In a real deployment the lineage module is replaced by Pangolin or Nextclade; the version
here is deliberately small and readable so the assignment logic, including when it refuses
to assign, is visible rather than hidden behind a model.

## Licence

MIT — see [LICENSE](LICENSE).

**Rita Muriuki** · PhD Computational Biology and Bioinformatics ·
[ORCID 0009-0006-6752-0715](https://orcid.org/0009-0006-6752-0715) ·
[LinkedIn](https://www.linkedin.com/in/rita-kendi-muriuki-8a1b34455/)
