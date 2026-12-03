# Changelog

All notable changes to **riboseq-flow** will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/).

---
## [Unreleased]

### Added

- `--psite_implementation r|python` to select the established R backend (default) or a faster Python reimplementation of riboWaltz 1.2.0. Python uses the existing pinned QC image, limits workers to task CPUs and retains the scientific tables and downstream inputs. Speedup depends on the dataset.
- Original riboWaltz diagnostic PDFs for the Python backend through a separate `PLOT_PSITE_QC` task, requesting one CPU and 6 GB by default. Compact plot inputs avoid rereading BAMs or full P-site tables; sample exclusion, offset values and length percentages are checked against riboWaltz. MultiQC and Flow expose the backend, diagnostics and software versions, including the ported algorithm version and separate R plotting dependencies.
- `--umi_dedup_tool umitools|umicollapse` to select UMI-tools (default) or the nf-core UMICollapse module for genome and transcriptome deduplication, using the existing UMI extraction settings and downstream output formats.
- `--cutadapt_first` to remove adapters before UMI-tools extraction, with quality trimming after extraction to preserve barcode boundaries. The default preprocessing order is unchanged.
- `--cutadapt_umi_5p` and `--cutadapt_umi_3p` for fixed-length UMI extraction at either or both read ends using Cutadapt. Adapter removal precedes extraction, followed by quality trimming, end cutting and length filtering. This mode requires `--with_umi --skip_umi_extract`.
- `--discard_untrimmed` to discard reads without a detected adapter.
- `--bowtie2_index` and `--fai` to reuse a prebuilt contaminants Bowtie2 index and genome FASTA index instead of rebuilding them.
- Flow schemas for genome preparation and ribo-seq analysis, including prepared-reference inputs, backend options and curated outputs. Existing transcript-info and transcript-FASTA inputs are exposed for reference reuse.
- Per-sample `psite_filter_status.tsv` outputs and a MultiQC filtering summary recording retained read lengths and exclusion reasons for both P-site implementations.
- Expanded regression tests for scientific-output parity, filtering outcomes, UMI processing and prepared-reference reuse, with CI coverage for the optional backends.

### Changed

- Reduced memory use in general ribo-seq QC through streamed BAM reading and disk-backed read selection and counting. The implementation uses the image's existing pysam dependency where supported, retains an R reader fallback, and preserves the reporting calculations and published output formats.
- Limited native-library and data.table threads to one in R P-site identification and recorded runtime/thread diagnostics. General ribo-seq QC receives the allocated task CPU count.
- Applied configured CPU, memory and time caps to process resource requests. Increased the `process_high` default memory request from 72 to 144 GB.
- Changed the default process error strategy from retry/finish to `ignore` and reduced the default `maxRetries` from two to one. Process-specific overrides still apply.
- Removed redundant BED sorting from deduplication exports. BED records retain coordinate order within each reference; reference order follows the BAM header instead of alphabetical order.
- Qualified custom Docker Hub container images with `docker.io` for explicit registry resolution, including Singularity runs.

### Fixed

- Kept the MultiQC P-site QC section when no samples pass filtering, displaying "P-site analysis skipped: no samples passed the filters." and each sample's exclusion reason. The outcome remains nonfatal, and per-sample table merging is skipped when no samples produce tables.
- Loaded the specified MultiQC YAML file explicitly with `--config` and reported the installed MultiQC package version.
- Applied sample prefixes to P-site task outputs and published results in per-sample mode, including runtime diagnostics, filtering status, offset/coverage tables and plots. Sample-prefixed tables merge into the existing combined filenames, and offset plots include sample IDs in both execution modes (e.g. `<sample_id>.27.pdf`).
- Resolved Bowtie2 index prefixes inside staged directories for both `.bt2` and `.bt2l` indexes and published generated indexes as reusable directories.

---
## [v1.4.0] - 2026-11-25
### Added
- `--psite_length_range` for P-site length filtering independently of read QC.
- `--psite_per_sample` for separate inference tasks, sample-specific diagnostics and merged offset/coverage tables.
- `--psite_transcripts all_cds` for transcripts present in the transcriptome BAM with an annotated CDS; representative selection remains the default.
- Strand-specific genomic P-site BigWig/bedGraph tracks and mapping statistics via `--genomic_psite_coverage` (alias: `--genomic_codon_coverage`), counting each unambiguous read once.
- riboWaltz MultiQC diagnostics: region/frame distributions, start/stop profiles and retained read lengths.
- RUST-inspired MultiQC heatmaps and most frequent/periodic length profiles, displaying lengths with at least 1,000 CDS P-sites. Full profiles and support tables are exported as TSVs.
- QC for the most periodic expected read length, a selected-length table, warnings for most abundant lengths outside the expected range, and a read 5' end profile around stop codons.
- Software versions grouped by process in the dedicated MultiQC section and `pipeline_info/software_versions.yml`.

### Changed
- Expanded the QC summary PDF with dominant-frame percentages and frame ratios for the expected range and selected lengths.
- Revised CPU/memory requests and reduced memory use in RUST and genomic P-site conversion.

### Fixed
- Safely quoted UMI patterns, Cutadapt adapter settings and the P-site inference script path to prevent shell-parsing errors.

---
## [v1.3.0] - 2026-11-23
### Added
- Added frame distributions and dominant-frame percentages for the most abundant useful read length.
- Added dominant / least abundant frame ratios for the expected read length range and the most abundant useful read length.
- Exported frame counts by read length and distances from start and stop codons in `riboseq_qc/qc_tables`, and combined QC metrics in `qc_summary.tsv.gz`.

### Changed
- Updated project licensing to MIT.
- Clarified the MultiQC frame plot title to identify the expected read length range.

### Fixed
- Filled missing UTR counts with zero so the MultiQC Region section remains a stacked bar chart, defaulting to percentages that sum to 100% per sample.

---
## [v1.2.3] - 2026-05-25
### Changed
- Pinned custom Docker container images to immutable SHA digests for reproducible execution.
- Updated Singularity pre-download instructions to use digest-pinned container references.
- Refined README wording for the "Why use riboseq-flow" section.

### Fixed
- Fixed `--skip_premap` runs so `--contaminants_fasta` is not required or checked when premapping is disabled.
- Replaced non-idiomatic bitwise `&` with logical `&&` in the `RUST_QC` skip condition.
- Pinned the GitHub Actions CI Nextflow version to `25.10.0`.

---
## [v1.2.2] - 2026-03-28
### Added
- Added .devcontainer for GitHub Codespaces support.

---

## [v1.2.1] - 2025-12-15
### Fixed
- Added `first()` to ensure the GTF channel can be reused for multiple samples for gene-level quantification with featureCounts (closes #89).

---

## [v1.2.0] - 2025-11-23
### Added
- Added CITATION.cff for GitHub “Cite this repository” support.
- Added Zenodo concept DOI badge and citation badge to README.
- Added Nextflow version badge (≥ 21.10.3).
- Added CODEOWNERS file for maintainership.
- Added NOTICE file for attribution.
- Added CHANGELOG.md.
- Added additional Nextflow versions tested in documentation.
- Added `base.config` for resource management.

### Changed
- Updated workflow metadata and licensing.
- Added MultiQC configuration file as an input to the `MULTIQC` process, closes [#98](https://github.com/iraiosub/riboseq-flow/issues/98).
- Cap resources for profile `test` testing and override base profile labels.
- Added one more sample in the samplesheet for for profile `test` testing.
- Change references path in CI.

### Fixed
- Removed `tag` directive from processes not requiring it, enabling compatibility with Nextflow `25.10.0`, closes [#99](https://github.com/iraiosub/riboseq-flow/issues/99).
- Bug in `PREPARE_RIBOSEQ_REFERENCE`, `params.gtf` now replaced with `genome_gtf`.

---

## [v1.1.1] - 2024-01-23

### Fixed
- Fixed PCA `if` statement and colors.

---

## [v1.1.0] - 2024-01-18

### Added
- Add option to count reads over CDS.

### Changed
- Updated PCA display in MultiQC.
- Bump STAR, samtools, MultiQC versions.
- Made saving of trimmed files and saving indexes for alignment optional.
- Tidy-up `CUTADAPT` module.
- Removed cutadapt TSO arguments.
- Use all adaptor-trimmed reads for mapping length analysis and useful reads calculations (instead of length-filtered).
- Renamed contaminants input param name.
- Documentation updates.


---

## [v1.0.2] - 2023-12-19

### Added
- Add read length filter qc to MultiQC.

### Changed
- Changed order of sections in MultiQC.
- Updated location of coverage tracks in docs.
- Clarifications in docs and MultiQC section descriptions.
- PCA performed only if multiple samples provided.

---

## [v1.0.1] - 2023-12-13

### Fixed
- Fixed P-site BED output.

### Changed
- Updated run instructions in documentation.

---
## [v1.0.0] - 2023-12-13

- The first main release of **riboseq-flow**.

[v1.4.0]: https://github.com/iraiosub/riboseq-flow/releases/tag/v1.4.0
[v1.3.0]: https://github.com/iraiosub/riboseq-flow/releases/tag/v1.3.0
[v1.2.3]: https://github.com/iraiosub/riboseq-flow/releases/tag/v1.2.3
[v1.2.2]: https://github.com/iraiosub/riboseq-flow/releases/tag/v1.2.2
[v1.2.1]: https://github.com/iraiosub/riboseq-flow/releases/tag/v1.2.1
[v1.2.0]: https://github.com/iraiosub/riboseq-flow/releases/tag/v1.2.0
[v1.1.1]: https://github.com/iraiosub/riboseq-flow/releases/tag/v1.1.1
[v1.1.0]: https://github.com/iraiosub/riboseq-flow/releases/tag/v1.1.0
[v1.0.2]: https://github.com/iraiosub/riboseq-flow/releases/tag/v1.0.2
[v1.0.1]: https://github.com/iraiosub/riboseq-flow/releases/tag/v1.0.1
[v1.0.0]: https://github.com/iraiosub/riboseq-flow/releases/tag/v1.0.0
