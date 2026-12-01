Run from the repository root:

```sh
python3 -m unittest discover -s tests/riboseq_qc
Rscript tests/riboseq_qc/test_streaming.R
```

The R test needs the existing QC R packages. It compares table values, types and
row order against the former in-memory algorithm, using several BAM batch sizes.
It covers multimappers across batches, longest-CDS selection and ties, duplicate
annotation rows, natural join keys, numeric-looking read names, secondary and
reverse alignments, missing sequences, indels, clipping, missing CDS coordinates,
empty BAMs and absent annotation matches. It also exercises dplyr's legacy locale
ordering. The Python tests require only the standard library.

To compare every artifact against an unchanged copy of the original script:

```sh
python3 tests/riboseq_qc/compare_outputs.py /path/to/original_riboseq_qc.R \
  --bam /path/to/reads.bam --transcript_info /path/to/info.tsv \
  --before_dedup /path/to/before.csv --expected_length 26:31 \
  --after_premap /path/to/premap.csv --after_dedup /path/to/dedup.csv
```

The comparator checks all combinations of the optional premapping/deduplication
inputs supplied. It compares compressed TSVs byte for byte and PDF bytes after
normalizing only the PDF device's creation/modification timestamps. During
implementation all ten artifacts matched on a randomized 5,000-alignment fixture
in all four combinations and a million-read fixture. Empty BAMs match at the
aggregation level; both complete scripts retain the existing region table error
with the locally installed tidyr version.

The updated implementation and all seven requested investigations are documented
in [BENCHMARKS.md](BENCHMARKS.md), with raw measurements in
[benchmark_results.json](benchmark_results.json). The repeated million-read
benchmark now measures 197 MiB / 13.46 seconds, versus 621 MiB / 21.51 seconds
for the previous implementation on the same host. The benchmark includes full
artifact comparisons and tests both distant multimappers and distinct distances.

The default path uses the existing pysam dependency and standard-library SQLite;
it needs no new package or container. Extra natural-join keys and non-integer
annotations keep the R fallback, as does an unavailable pysam import. Counting
caches are bounded and spill to disk. R still receives complete distributions for
unchanged reports and plots. Backend memory is controlled; reporting memory can
grow with the number of exported groups.

Temporary database/sort files live in a private task directory and are removed
on success or a handled error. Allow more disk than the compressed BAM size.
`RIBOSEQ_QC_THREADS` still comes from Nextflow's `task.cpus`; direct invocation
defaults to one. `RIBOSEQ_QC_READER=r` can force the fallback for testing.
`RIBOSEQ_QC_PROFILE=/absolute/path/trace.tsv` enables optional diagnostic timing;
neither variable changes public R arguments or scientific output formats.
