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

A local benchmark with 1,000,000 distinct 28 nt reads over one transcript reduced
peak process-tree RSS from 1,594 MiB to 615 MiB. Wall time was 22.7 s before and
20.6 s after. The new run used three CPU slots. These are fixture measurements;
actual memory also depends on the number of distinct distance/length groups
retained for the existing R plots. Smaller batches and collection after every
batch saved about 20 MiB but increased runtime, so the default remains 100,000
alignments per batch.

The implementation uses temporary disk space for compact alignments, a SQLite
database/index, external sorts and reduced tables, in a private directory under
the task working directory. It removes that directory on success or a handled
error. Allow more temporary disk than the compressed BAM size. Python and SQLite
come from the existing QC image; no new R packages, Cython or container rebuild
are required. `RIBOSEQ_QC_THREADS` is set internally from Nextflow's `task.cpus`;
direct script execution defaults to one. It controls the compact TSV writer and
SQLite's auxiliary sorting workers where supported by the SQLite build. SQLite
uses a 16 MiB page cache, disk-backed temporary storage and no memory mapping; see
[SQLite PRAGMA documentation](https://sqlite.org/pragma.html).
