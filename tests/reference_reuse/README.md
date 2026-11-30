# Reference reuse regression

Run `python3 tests/reference_reuse/run_test.py [nextflow command ...]`, e.g.
`python3 tests/reference_reuse/run_test.py java -jar /path/to/nextflow.jar`
(default: `nextflow` on the PATH).

The test imports the production `PREPARE_RIBOSEQ_REFERENCE` subworkflow and
`PREMAP` module and substitutes only bowtie2, bowtie2-build, samtools and pigz.
It checks that:

1. with no `--bowtie2_index` / `--fai`, both are built, the index is emitted as
   one `bowtie2` directory, and premapping resolves the index prefix inside it;
2. with both supplied (under different names), `BOWTIE2_BUILD` and
   `SAMTOOLS_FAIDX` are not launched and premapping uses the supplied index;
3. a `--bowtie2_index` that is not a directory is refused.

This tests Nextflow channel wiring, staging and the shell that locates the
index. It does not run the real tools or check alignments, and it does not
cover the `publishDir` rules in `conf/modules.config`. Validate a real run in
Flow after deployment.
