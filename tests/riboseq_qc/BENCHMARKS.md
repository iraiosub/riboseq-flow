The default path now uses the image's existing pysam dependency, QNAME UPSERTs,
and a bounded one-pass reducer. R loads reporting packages after reduction and
keeps the original reporting/plotting calculations. The R reader remains available
for annotations with additional natural-join keys, non-integer coordinates or an
unavailable pysam import. The Nextflow module, public R options, container and
published output names are unchanged.

Fresh-process measurements on the same local machine (three CPU slots):

| Fixture | Implementation | Wall time (s) | Peak process-tree RSS (MiB) |
|---|---|---:|---:|
| 1M unique reads, 600 positions | Original R | 21.25 | 1,590 |
| Same | Previous implementation, a47a916 | 21.51 | 621 |
| Same | Optimised | **13.46** | **197** |
| 1M alignments, 500k QNAMEs across two transcripts | Original R | 104.15 | 1,183 |
| Same | Previous implementation | 18.95 | 588 |
| Same | Optimised | **12.94** | **197** |
| 1M unique reads, 1M distinct positions | Previous implementation | 52.17 | 847 |
| Same | Optimised | **41.21** | **500** |

The first fixture uses medians of three runs per implementation, with alternating
execution order. Its optimised runs ranged from 12.09 to 15.80 seconds and 196.9
to 197.4 MiB. The other two fixtures have one complete run per implementation.
The historical unique fixture retains its generated read order; the other two
BAMs are coordinate-sorted to exercise the ordering used by the workflow.
Every run compared all ten artifacts byte for byte, normalizing only PDF creation
and modification dates. The dense-fixture improvement relative to the repeated
previous implementation is 37% in time and 68% in peak RSS. The supplied earlier
20.6 s / 615 MiB benchmark is consistent with this machine's run-to-run variation.

The sampler includes R, Python and child processes, using `ps` about every 75 ms.
It reports summed RSS, not PSS or R's heap allocation counters. Each measurement
starts a fresh process; input files were in the filesystem cache. The host has
8 logical CPUs and 16 GiB RAM, macOS x86-64, R 4.4.0, Python 3.8.5, SQLite 3.41.2,
pysam 0.21.0, dplyr 1.1.4 and data.table 1.15.4. Docker's daemon was unavailable,
so these are local measurements, not measurements inside the pinned image.
Python syntax was also checked against Python 3.7. No package was installed or
container changed. pysam is declared by the already pinned
[mapping-length-analysis 0.0.2 metadata](https://pypi.org/pypi/mapping-length-analysis/0.0.2/json).

Profiling the previous implementation on the dense million-read fixture identified
two principal costs: package loading and SQLite reduction. A single instrumented
run measured the following. Memory is sampled resident memory during that stage;
peaks from different stages must not be added together.

| Previous stage | Seconds | Stage process peak MiB | Whole process tree peak MiB |
|---|---:|---:|---:|
| R package loading | 5.66 | 377 | 377 |
| BAM reading | 1.65 | 468 | 468 |
| Annotation joins and positional preparation | 1.20 | 492 | 492 |
| Compact TSV writing | 0.19 | 452 | 452 |
| SQLite ingestion | 5.03 | 30 | 475 |
| Secondary indexing | 0.64 | 72 | 517 |
| Deduplication and `useful` materialisation | 1.86 | 98 | 543 |
| Frame aggregation/export | 0.60 | 115 | 559 |
| Start-distance aggregation/export | 0.65 | 131 | 575 |
| End-distance aggregation/export | 0.61 | 147 | 591 |
| Length aggregation/export | 0.36 | 163 | 607 |
| Region aggregation/export | 0.46 | 179 | 623 |
| PDF generation | 2.30 | 490 | 490 |

Rsamtools/Bioconductor loading alone took 3.53 seconds; tidyverse took 1.93 seconds.
R retained about 445 MiB while waiting for Python. The five separate SQL
aggregations increased Python's RSS successively despite the 16 MiB page cache.
TSV writing was a small part of the cost. Startup, option parsing, table loading,
report construction and other R work account for the remaining wall time.

In a separate instrumented optimised run, the BAM read stage took 0.69 seconds,
annotation/position/payload preparation took 1.45 seconds, SQLite ingestion plus
UPSERTs took another 3.00 seconds excluding preparation, selection ordering took
0.46 seconds, all five aggregations took 0.90 seconds and PDF generation took
1.69 seconds. There is no alignment TSV, secondary index or `useful` table on
this path. Reporting package loading took 0.72 seconds, after Python exited.
The complete profile was 11.72 seconds / 197 MiB. Profiles are illustrative single
runs; use the repeated uninstrumented figures for end-to-end comparisons.

All requested chunk sizes were tested in fresh R processes on the dense fixture.
The following isolates the reader/TSV stage before the Python reducer and plots;
package loading is included in total time. Every emitted compact TSV was identical.

| Reader | Batch | Total s | Read s | Join/prepare s | Write s | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|
| tidyverse | 10k | 11.09 | 1.90 | 2.38 | 0.22 | 460 |
| tidyverse | 25k | 9.21 | 1.34 | 1.50 | 0.21 | 457 |
| tidyverse | 50k | 8.74 | 1.47 | 1.11 | 0.18 | 472 |
| tidyverse | 100k | 8.80 | 1.50 | 1.10 | 0.17 | 491 |
| data.table | 10k | 9.14 | 1.81 | 0.91 | 0.23 | 458 |
| data.table | 25k | 9.42 | 1.60 | 0.83 | 0.20 | 456 |
| data.table | 50k | 10.10 | 1.25 | 1.00 | 0.18 | 487 |
| data.table | 100k | 8.59 | 1.41 | 0.87 | 0.19 | 508 |

Package-loading variability affects the totals. data.table improves the join work
most clearly at 10k/25k. The retained fallback uses 25k batches, an annotation
index, sequence widths without converting sequences to character, and no unused
annotation columns. More complex natural joins still use dplyr's original type
coercion and NA semantics. Floating values use lossless hexadecimal encoding before
selection/grouping; NA and NaN remain distinct. Only the packages used by the
report are loaded, and Rsamtools is loaded only for the fallback.

Backend ablations on the same million-row compact input were also measured:

| Prototype | Seconds | Peak backend MiB |
|---|---:|---:|
| Append + index + streamed selection + flat counters | 9.51 | 98 |
| Best-per-QNAME UPSERT + flat counters | 9.62 | 73 |
| UPSERT encoded payload + bounded signature cache | 6.77 | 75 |
| External grouping, selection, order restoration and cached counting | 6.79 | 35 |

UPSERT alone did not provide a worthwhile time improvement. Encoding the positional
payload once, deferring decoding until after selection, and counting repeated
signatures made the difference. `WITHOUT ROWID` stores the QNAME key and best
alignment together. Every occurrence increments `copies`; a strictly greater
non-missing CDS replaces the payload, and equal/all-missing ties retain the first
alignment. Singleton BAM/join order and grouped duplicate-QNAME collation are
restored before counting. Splitting the ordering into two SQL queries was also
rejected (7.47 s versus 6.60 s for the single-query direct-BAM backend).

The reducer reads selected records once. Its caches hold at most 8,192 positional
signatures and 65,536 aggregate groups, then spill counts and first-occurrence
ordinals to SQLite. All distances are retained. The page cache is 16 MiB, temporary
sorts use files, and memory mapping is disabled. High-cardinality data therefore
increase disk space rather than an unbounded Python dictionary.

There is a CPU/memory trade-off for sparse TSV data: a preliminary million-row
all-distinct-distance backend test took 21.72 seconds / 102 MiB with counters,
versus 12.91 seconds / 210 MiB before. Native batched spill merging (21.30 s /
121 MiB) and columnar materialisation/grouping (23.12 s / 196 MiB) were tested and
rejected. The complete packed-BAM pipeline still improved both measurements on
that stress fixture (41.21 s / 500 MiB versus 52.17 s / 847 MiB). R reporting memory
continues to depend on the number of exported groups: this is why the stress run
uses more than the dense run's 197 MiB. These results do not establish a universal
runtime improvement for every fallback annotation and data distribution.

Streaming from R to Python was tested with a blocking pipe. A forced R-reader run
with a file took 23.02 seconds / 454 MiB; `write.table()` to a pipe took 17.90 seconds
/ 465 MiB; explicit `writeLines()`/hexadecimal serialization took 26.10 seconds /
505 MiB. These prototypes reproduced the outputs, but increased peak memory and
serialization complexity. They were not retained. The default pysam path already
eliminates the full alignment TSV; its annotation transfer is only four columns
per transcript. The exceptional R path retains the compact temporary TSV.

Read-name grouping cannot be assumed. Both mapping and deduplication modules call
coordinate sorting, and the coordinate-sorted test BAM's first QNAME reappears
at alignment 500,001 after other names. No header-based or consecutive-only
shortcut is used. The external-sort prototype carries original ordinals, groups
by QNAME, preserves longest-CDS/first-occurrence selection, then sorts selected
records back into singleton/duplicate output order. Its two sorts cost 0.69 and
1.05 seconds; preparation, selection and counting account for the rest of its
6.79 seconds. It used less backend memory but did not lower overall memory below
the R report, took similar time and required more temporary disk/commands, so
SQLite was retained. Sorting only by QNAME without carrying original ordinals
would not preserve first-occurrence ties and output order.

Validation includes exact original-R table values, types and order for both reader
paths; numeric-looking/quoted QNAMEs; absent sequences; clipping/indels; unmapped,
reverse, secondary and supplementary alignments; negative distances; annotation
duplicates; extra natural-join keys; missing coordinates/CDS lengths; close floating
CDS ties; NA versus NaN; infinities; C and legacy locale ordering; forced cache
spills; empty BAMs; and absent transcript matches. Empty BAM tables match; both
full scripts retain the existing zero-useful-read `complete()` error under this
local tidyr version. All four optional-input combinations matched the original's
ten artifacts. The simulated missing-pysam fallback also matched all ten original
artifacts. No distance distribution is cropped before export; plot limits are unchanged.

Reproduce the end-to-end runs from the repository root:

```sh
mkdir -p /tmp/qc-before
# Previous implementation, including its own helper.
git show a47a916:bin/riboseq_qc.R > /tmp/qc-before/riboseq_qc.R
git show a47a916:bin/riboseq_qc_tables.py > /tmp/qc-before/riboseq_qc_tables.py
python3 tests/riboseq_qc/make_benchmark_fixtures.py /tmp/qc-inputs
python3 tests/riboseq_qc/benchmark.py --repeat 3 --threads 3 \
  --script before=/tmp/qc-before/riboseq_qc.R --script after=bin/riboseq_qc.R \
  --bam /tmp/qc-inputs/unique/reads.bam \
  --transcript-info /tmp/qc-inputs/unique/info.tsv \
  --before-dedup /tmp/qc-inputs/unique/before.csv --output /tmp/qc-results
```

Use `multimap` or `diverse` instead of `unique` for the other fixtures. Use a fresh
output directory for each run. The original in-memory R script is available with
`git show a47a916^:bin/riboseq_qc.R`. `--profile` enables the current script's
optional stage trace. To profile the previous implementation:

```sh
python3 tests/riboseq_qc/profile_reference.py /tmp/qc-before /tmp/qc-profile
# Pass --profile and --script before=/tmp/qc-profile/riboseq_qc.R to benchmark.py.
```

`experiments.py` retains the isolated flat-counter and external-sort prototypes
for seven-column numeric compact TSV fixtures; it is not pipeline code. Run
`python3 tests/riboseq_qc/experiments.py --help` for its interface. The complete
measurements, stage samples summarized by stage, and environment metadata are in
[benchmark_results.json](benchmark_results.json). Timing depends on the host,
package versions, disk, QNAME repetition and positional diversity; production
sample/container validation remains advisable.
