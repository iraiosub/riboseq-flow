# Changelog

All notable changes to **riboseq-flow** will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/).

---
## [Unreleased]
### Added
- `--psite_implementation r|python`, keeping R as the default. The optional faster Python reimplementation of riboWaltz 1.2.0 uses the existing pinned QC image and task-limited workers, with the original riboWaltz plots and offset checks in a separate R task. Speedup depends on the dataset. Both paths share plotting functions and retain the existing tables, filenames and downstream inputs.
- `--umi_dedup_tool umicollapse` to deduplicate genome and transcriptome alignments with the nf-core UMICollapse module, keeping UMI-tools as the default and retaining the existing UMI parameters and downstream outputs.
- `--cutadapt_first` to trim adapters before UMI extraction, for UMIs at the 3' end of the read or split between both ends. The default order is unchanged.
- `--discard_untrimmed` to discard reads in which no adapter was found.

### Changed
- The Python P-site backend now passes compact read-window and count tables to the original riboWaltz plotting functions. `PLOT_PSITE_QC` no longer stages BAMs or full P-site tables and uses `process_single` (one CPU, 6 GB by default), while retaining diagnostic PDFs and checking offset percentages as well as offset values.
- Removed redundant BED sorting from genome and transcriptome deduplication exports for both UMI-tools and UMICollapse. BED records retain coordinate order within each reference; reference order now follows the BAM header instead of alphabetical order.

### Fixed
- Retain the MultiQC P-site QC section when no samples pass filtering, with an explicit skipped message and per-sample exclusion reasons from both implementations. Export sample filtering outcomes even when no P-site tables are produced, while keeping the skipped analysis nonfatal.
- Flow diagnostic PDF outputs for the Python P-site backend, explicit backend provenance in MultiQC P-site QC, and the ported algorithm version alongside Python dependencies in the Software Versions table. MultiQC now explicitly loads the configured YAML file.
- Sample prefixes on P-site filenames in task outputs as well as published results with `--psite_per_sample`, including runtime diagnostics, offset/coverage tables and plots. Offset plots include sample prefixes in both execution modes (e.g. `<sample_id>.27.pdf`).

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
