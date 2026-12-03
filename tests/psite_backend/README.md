# riboWaltz implementation regression

Run from the repository root:

```bash
python3 -m unittest discover -s tests/psite_backend -p test_python.py
python3 tests/psite_backend/run_test.py --profile docker
python3 tests/psite_backend/run_filter_test.py --profile docker
```

The integration test uses the production Nextflow modules and their pinned
containers. Its host Python needs pysam to create the input BAMs. Omit
`--profile docker` when the required R and Python packages are installed locally,
or use `--profile singularity`. The R implementation requires riboWaltz 1.2.0.
`--quick` runs only the per-sample/all-CDS/read-name case.

The synthetic reference includes both genomic strands, a transcript named
`filler` to catch collisions with QC placeholder rows, an unobserved CDS,
non-default BAM/sample names and a numeric-looking read name,
rejected lengths, reverse alignments, indels at the import-filter boundary, and
a bimodal read length with distinct temporary/corrected offsets. The four cases
cover both offset methods, both transcript selections, both execution modes and
read-name retention. Every published scientific table and MultiQC JSON is
compared between implementations. Every PDF must be byte-identical after
normalising its creation/modification dates. Runtime and software metadata are
checked separately because the implementations use different software. The
production MultiQC module is run for both implementations; all four P-site QC
sections, the selected backend and the native software versions table must be
present. Only the explicit backend description is normalised when comparing
the scientific MultiQC sections.

Nextflow traces must show one CPU for each Python-backend plotting task. Its work
directory must contain the compact QC handoff with no staged BAM or full P-site
table, and the handoff must remain unpublished.

The filtering regression uses samples with no periodic read lengths and samples
with periodic reads but none overlapping the start codon. Both implementations
must exit successfully, publish each sample's filtering status, and retain the
P-site QC section in the rendered MultiQC report. Mixed runs retain plots for
passing samples and list excluded samples; all-filtered runs show the skipped
message without inventing scientific plots. Both per-sample and combined modes
are checked, including matching tables and PDFs where produced.

The standalone `psite_test.nf` also runs the production P-site stages on existing
transcriptome BAMs, without remapping reads. Supply an input CSV with `sample,bam`
columns and the matching genome FASTA, GTF and transcript-info table:

```bash
nextflow run psite_test.nf -profile crick,singularity \
  --input psite_samples.csv --fasta genome.fa --gtf genes.gtf \
  --transcript_info transcripts.tsv --psite_implementation python \
  --psite_per_sample --psite_transcripts all_cds \
  --expected_length 18:35 --periodicity_threshold 45 \
  --outdir results_python_psites
```

This focused workflow includes offset/coverage merging, the original R PDFs,
MultiQC summaries and software provenance. `--genomic_psite_coverage` retains
read names in its P-site tables for validation; genomic track conversion remains
covered by the main pipeline and `tests/psite_tracks`.

For the full Rollins pipeline test on CAMP, including read processing, alignment,
genomic tracks and all QC stages, submit the accompanying script from a checkout:

```bash
export PSITE_REPO="$PWD"
sbatch tests/psite_backend/run_rollins.sh
```

The default uses all 14 samples from the original samplesheet and writes to a
separate run directory. `PSITE_RUN_DIR` and `PSITE_INPUT` can override those paths;
`PSITE_STAR_INDEX`, `PSITE_FASTA` and `PSITE_GTF` can supply the matching existing
GRCh38 references. The script records the tested commit and reports task errors.
