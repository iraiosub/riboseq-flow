# UMI deduplication regression

Run `python3 tests/umi_dedup/run_test.py [nextflow command ...]` with Nextflow,
UMI-tools, UMICollapse 1.1.0, SAMtools and BEDTools available on `PATH`.
The tools run locally and all inputs and outputs live in a temporary directory.

The test imports the production `DEDUPLICATE` subworkflow, defaults and module
configuration. It checks the default UMI-tools branch and UMICollapse with `_`,
`rbc:` and `.` separators, using two samples and both genome and transcriptome
channels. It verifies directional grouping, usable coordinate-sorted BAMs and
indexes, BED contents, unchanged sample IDs and output names, native logs,
read-fate counters, emitted software versions, rejection of an invalid tool,
and propagation of UMICollapse failures through its logging pipe.

The installed nf-core UMICollapse module is pinned to
`05954dab2ff481bcb999f24455da29a5828af08d`, also used by nf-core/rnaseq 3.20.0,
to retain `versions.yml` and compatibility with the pipeline's Nextflow versions.
