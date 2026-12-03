[![DOI](https://zenodo.org/badge/552979223.svg)](https://zenodo.org/doi/10.5281/zenodo.10372020)
[![Cite riboseq-flow](https://img.shields.io/badge/Cite%20this%20workflow-DOI:10.12688/wellcomeopenres.21000.1-blue.svg)](https://doi.org/10.12688/wellcomeopenres.21000.1)
[![CI](https://github.com/iraiosub/riboseq-flow/actions/workflows/riboseq-flow-ci.yml/badge.svg)](https://github.com/iraiosub/riboseq-flow/actions/workflows/riboseq-flow-ci.yml)
![Nextflow](https://img.shields.io/badge/nextflow->=21.10.3-23aa62?logo=nextflow)
![GitHub Repo stars](https://img.shields.io/github/stars/iraiosub/riboseq-flow?style=social)
![GitHub release (latest)](https://img.shields.io/github/v/release/iraiosub/riboseq-flow)


# riboseq-flow - A Nextflow DSL2 pipeline to perform ribo-seq data analysis and comprehensive quality control

riboseq-flow is released under the [MIT License](LICENSE). Third-party tools and data retain their respective licenses.


## Citation

If you use **riboseq-flow**, please cite:

> **Iosub IA, Wilkins OG and Ule J.**
> *Riboseq-flow: A streamlined, reliable pipeline for ribosome profiling data analysis and quality control*
> **Wellcome Open Research 2024**, **9:179**
> [https://doi.org/10.12688/wellcomeopenres.21000.1](https://doi.org/10.12688/wellcomeopenres.21000.1)

## Table of contents

1. [Introduction](#introduction)
2. [Pipeline summary](#pipeline-summary)
3. [Quick start (test the pipeline)](#quick-start-test-the-pipeline-with-a-minimal-dataset)
4. [Quick start (run the pipeline on your data)](#quick-start-run-the-pipeline-on-your-data)
5. [Pipeline parameters](#pipeline-parameters)
6. [Pipeline outputs](#pipeline-outputs)
7. [Pre-download container images](#pre-download-container-images)
8. [Authors and contact](#authors-and-contact)
9. [Issues and contributions](#issues-and-contributions)
10. [Contributing guidelines](#contributing-guidelines)

## Introduction

riboseq-flow is a Nextflow DSL2 pipeline for the analysis and quality control of ribo-seq data.

## Pipeline summary

1. UMI extraction ([`UMI-tools`](https://umi-tools.readthedocs.io/en/latest/)) (Optional)
2. Adapter and quality trimming, read length filtering ([`Cutadapt`](https://cutadapt.readthedocs.io)) (Optional)
3. Read QC ([`FastQC`](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/))
4. Pre-mapping to remove reads mapping to contaminants ([`Bowtie2`](https://bowtie-bio.sourceforge.net/bowtie2/index.shtml), [`SAMtools`](https://sourceforge.net/projects/samtools/files/samtools/)) (Optional)
5. Mapping to the genome and transcriptome ([`STAR`](https://github.com/alexdobin/STAR))
6. UMI-based deduplication ([`UMI-tools`](https://umi-tools.readthedocs.io/en/latest/) or [`UMICollapse`](https://github.com/Daniel-Liu-c0deb0t/UMICollapse), [`SAMtools`](https://sourceforge.net/projects/samtools/files/samtools/), [`BEDTools`](https://github.com/arq5x/bedtools2/)) (Optional)
7. Extensive QC specialised for ribo-seq ([`mapping_length_analysis`](https://pypi.org/project/mapping-length-analysis/),[`R`](https://www.r-project.org/)) (Optional)
8. Gene-level read quantification ([`FeatureCounts`](https://subread.sourceforge.net/))
9. P-site identification, CDS occupancy and P-site diagnostics ([`riboWaltz`](https://github.com/LabTranslationalArchitectomics/riboWaltz/)) (Optional)
10. Principal Component Analysis (PCA) using gene-level read counts and P-site counts over CDS regions ([`DESeq2`](https://bioconductor.org/packages/release/bioc/html/DESeq2.html))
11. Generation of coverage tracks ([`deepTools`](https://deeptools.readthedocs.io/en/develop/))
12. Design of sgRNA templates to deplete unwanted abundant contaminants ([`Ribocutter`](https://www.biorxiv.org/content/10.1101/2021.07.14.451473v1.full)) (Optional)
13. MultiQC report of reads QC, mapping statistics, PCA and summarised ribo-seq QC metrics ([`MultiQC`](https://multiqc.info/))
14. Tracking reads and visualisation of read fate through the key pipeline steps ([`networkD3`](https://www.rdocumentation.org/packages/networkD3/))

![Pipeline summary](img/dataflow.png "Pipeline summary")


## Quick start (test the pipeline with a minimal dataset)

1. Ensure `Nextflow`(version `21.10.3` or later) and `Docker` or `Singularity` (version `3.6.4` or later) are installed on your system.
Nextflow installation instructions can be found [here](https://nf-co.re/docs/usage/installation).
We recommend using Nextflow with `Java 17.0.9` or later.

**Note:** The pipeline has been tested on with `Nextflow` versions `21.10.3`, `22.10.3`, `23.04.2`, `23.10.0`, `24.10.2` and `25.10.0`. Nextflow versions newer than `25.10.0` are not yet officially supported.

2. Pull the desired version of the pipeline from the GitHub repository:

```
nextflow pull iraiosub/riboseq-flow -r v1.4.0
```

3. Run the pipeline on the provided test dataset:

Using Singularity:

```
nextflow run iraiosub/riboseq-flow -r v1.4.0 -profile test,singularity
```

or using Docker:

```
nextflow run iraiosub/riboseq-flow -r v1.4.0 -profile test,docker
```

4. Check succesful execution.


## Quick start (run the pipeline on your data)

1. Ensure `Nextflow` and `Docker`/`Singularity` are installed on your system.
2. Pull the desired version of the pipeline from the GitHub repository:

```
nextflow pull iraiosub/riboseq-flow -r v1.4.0
```

3. Create a samplesheet `samplesheet.csv` with information about the samples you would like to analyse before running the pipeline. It has to be a comma-separated file with 2 columns, and a header row as shown in the example below.

**Note:** Only single-end read data can be used as input; if you used paired-end sequencing make sure the correct read is used for the analysis.

```
sample,fastq
sample1,/path/to/file1.fastq.gz
sample2,/path/to/file2.fastq.gz
sample3,/path/to/file3.fastq.gz
```

4. Run the pipeline. The typical command for running the pipeline is as follows (the minimum parameters have been specified):

```
nextflow run iraiosub/riboseq-flow -r v1.4.0 \
-profile singularity,crick \
-resume \
--input samplesheet.csv \
--fasta /path/to/fasta \
--gtf /path/to/gtf \
--contaminants_fasta /path/to/contaminants_fasta \
--strandedness forward
```

## Pipeline parameters

### Core Nextflow arguments

- `-profile`: specifies a configuration profile. Profiles can give configuration presets for different compute environments. Options are `test`, `docker`,`singularity` and `crick` depending on the system being used and resources available. Others can be found at [nf-core](https://github.com/nf-core/configs).
- `-resume`: specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files'contents as well.

### General parameters

- `--input` specifies the input sample sheet
- `--outdir` specifies the output results directory
    - default: `./results`
- `--tracedir` specifies the pipeline run trace directory
    - default: `./results/pipeline_info`

### Genome parameters

The pipeline is compatible with any well-annotated organism for which a FASTA genone file and GTF annotation (and ideally rRNA and other contaminat sequences) are available. Recommended sources for these files are [GENCODE](https://www.gencodegenes.org/) and [Ensembl](https://www.ensembl.org/index.html).
**Important:** The GTF file must include UTR annotations, and the format should follow the standards set by Ensembl or GENCODE.

_Simplified Option for Human and Mouse:_

Use the `--org` flag to automatically download and set up reference files for human or mouse genomes, eliminating the need to manually provide them.
Available options for `--org` are `GRCh38` (human) and `GRCm39` (mouse).

When `--org` is specified, all annotation files are sourced from the paths in the [genomes.config](https://github.com/iraiosub/riboseq-flow/blob/main/conf/genomes.config) file.

_Manual Annotation File Specification:_

If `--org` is not specified, the user needs to provide full paths to all required annotation files:

- `--fasta` path to the FASTA genome file
- `--gtf` path to the GTF annotation file
- `--contaminants_fasta` path to the FASTA file of abundant RNA contaminants (like rRNA). (Required if pre-mapping is enabled)
- `--star_index` path to directory of pre-built STAR index (Optional). If not provided, the pipeline will generate the STAR index.
- `--transcript_info` path to TSV file with a single representative transcript for each gene, with information on CDS start, length, end and transcript length (Optional).  If not provided, the pipeline will create it using the GTF file, selecting the longest CDS transcript per gene. The transcript IDs in this file must match those in the GTF file. An example file format can be found [here](https://github.com/iraiosub/riboseq-flow/blob/main/assets/transcript_info/gencode.v44.primary_assembly.annotation.longest_cds.transcript_info.tsv). 
- `--transcript_fasta` path to transcripts FASTA (full sequence, including CDS and UTRs) and matches the `transcript_info` file. Required if supplying `transcript_info` in representative mode. With `--psite_transcripts all_cds`, the P-site FASTA is generated separately from the GTF. If no `transcript_info` is supplied, the pipeline generates the representative FASTA as before.
- `--bowtie2_index` path to directory of pre-built Bowtie2 index of the contaminants FASTA (Optional). If not provided, the pipeline will generate the Bowtie2 index.
- `--fai` path to the samtools FASTA index (`.fai`) of the genome FASTA (Optional). If not provided, the pipeline will generate it.

- `--save_index` save the Bowtie2 and STAR indexes generated by the pipeline. By default, not enabled.

### Tool specific parameters

The pipeline allows the user to set preferred parameter values, or the option to skip pipeline steps, as detailed below. 
Most parameters have default values, which will be used by the pipeline unless the user overrides them by adding the appropriate options to the run script. 
Where a default value is missing, the user must provide an appropriate value. All pre-defined parameter values are listed [here](https://github.com/iraiosub/riboseq-flow/blob/main/conf/defaults.config).

#### UMI options

The pipeline supports UMI-based deduplication. If UMIs were used, you must explicitly specify so by providing the appropriate arguments.

- `--with_umi` enables UMI-based read deduplication. Use if you used UMIs in your protocol. By default, not enabled.
- `--umi_dedup_tool` selects `umitools` (default) or `umicollapse` for deduplication of both genome and transcriptome alignments. For UMICollapse, use `--with_umi --umi_dedup_tool umicollapse`. UMI extraction still uses the existing UMI-tools or Cutadapt options.
- `--skip_umi_extract` skips UMI-tools extraction when UMIs have already been moved to the headers, when using the Cutadapt UMI length options below, or when UMIs were not used
- `--umi_extract_method` specify method to extract the UMI barcode (options: `string` (default) or `regex`)
- `--umi_pattern` specifies the UMI barcode pattern,  e.g. 'NNNNN' indicates that the first 5 nucleotides of the read are from the UMI.
- `--cutadapt_first` removes adapters before UMI-tools extraction. Quality trimming follows UMI extraction; `--cut_end` and length filtering still run afterward. By default, not enabled. Use for UMIs at the 3' end of the read, or split between both ends (see below).
- `--umi_separator` specifies the UMI barcode separator (default: `_`; use `rbc:` if Ultraplex was used for demultiplexing)
- `--cutadapt_umi_5p` and `--cutadapt_umi_3p` extract fixed-length UMIs from the 5' and 3' ends of adapter-trimmed reads using multithreaded Cutadapt (non-negative integers, both default to `0`).

UMICollapse uses its default directional algorithm and the memory-saving `--two-pass` mode, with the existing `--umi_separator`.

For example, extract a 4 nt UMI from each end with:

```sh
--with_umi --skip_umi_extract --cutadapt_umi_5p 4 --cutadapt_umi_3p 4 --umi_separator _
```

With either Cutadapt UMI length positive, adapters are removed first, the UMIs are cut and concatenated in 5'-then-3' order into the read ID (`@readID_ACGTTTAA`), quality trimming follows, then `--cut_end` removes any additional non-UMI bases and the usual minimum-length filter is applied. Quality trimming is delayed so that low-quality UMI bases cannot shift the barcode boundaries. UMI-tools with `--cutadapt_first` uses the same order of operations. Reads shorter than the combined UMI length after adapter trimming are discarded. The `trimmed_fastq` channel used by Ribocutter already has the UMIs removed, before `cut_end` and length filtering. Header comments are retained; `--umi_separator` supports letters, digits, `_`, `.`, `:`, and `-`. UMI-based deduplication uses the selected tool and the same separator.

This mode requires `--with_umi`, `--skip_umi_extract`, and trimming enabled. It handles fixed-length end UMIs; use UMI-tools for variable-length or internal barcode patterns. `--cutadapt_first` is unnecessary for this mode. With both lengths `0`, Cutadapt UMI extraction is disabled and the default UMI-tools order is unchanged. For a 3' UMI, the last bases of a read without a detected adapter may be insert sequence instead of the UMI; use a known 3' adapter and `--discard_untrimmed` when that boundary is uncertain. With multiple adapters, Cutadapt's discard rule requires any adapter match, not specifically the 3' adapter. The intermediate adapter-only FASTQ remains internal; the saved public FASTQs keep their existing names and stages, with an additional `*.cutadapt_umi.log` reporting extraction and quality trimming.

**UMIs at the 3' end of the read:** by default UMIs are extracted from the raw reads, where a 3' UMI is followed by the 3' adapter. The pattern then has to match the adapter itself (e.g. `(?P<umi_1>.{4})(?P<discard_1>TGGAATTCTC.*)$`), and reads with a sequencing error in the adapter, or with only a few bases of it, do not match and are discarded. With `--cutadapt_first`, `cutadapt` removes the adapter first, tolerating errors and partial adapters, and the pattern is anchored to the end of the trimmed read instead (e.g. `--umi_extract_method regex --umi_pattern '^(?P<umi_1>.{4}).*?(?P<umi_2>.{4})$'` for 4 nt UMIs at both ends). Bases are still cut from read ends (`--cut_end`) and reads filtered on length after UMI extraction, as in the default order. In a read where no adapter was found, the last bases of the read are taken as the 3' UMI, although they may not be the UMI: add `--discard_untrimmed` to discard such reads.

With `--cutadapt_first`, quality trimming now follows UMI extraction to protect barcode boundaries. This corrects the earlier behavior that quality-trimmed reads before recording their UMIs. Existing runs without this flag are unchanged; affected low-quality reads using the flag can have different barcodes or retained insert lengths.

#### Read trimming and filtering options

When extracting UMIs, the processing order is:

| Extraction mode | Processing order |
| --- | --- |
| UMI-tools, default order | UMI extraction → quality trimming → adapter removal → `cut_end` → minimum-length filtering |
| UMI-tools with `--cutadapt_first` | Adapter removal → UMI extraction → quality trimming → `cut_end` → minimum-length filtering |
| Cutadapt fixed-length UMIs | Adapter removal → UMI extraction → quality trimming → `cut_end` → minimum-length filtering |

`cut_end` always acts on the remaining insert after UMI extraction. For example, with a 3 nt 5' UMI and `cut_end 1`, `ACG|T|INSERT` becomes `INSERT`, with `ACG` retained in the header. The extra `T` is removed after the UMI.

- `--skip_trimming` skip the adapter and quality trimming and length filtering step
- `--save_trimmed` save the final and intermediate FASTQ files produced during the trimming steps. By default, not enabled.
- `--adapter_threeprime` sequence of 3' adapter (equivalent to `-a` in `cutadapt`)
- `--adapter_fiveprime` sequence of 5' adapter (equivalent to `-g` in `cutadapt`)
- `--times_trimmed` number of times a read will be adaptor trimmed (default: `1`)
- `--discard_untrimmed` discard reads in which no adapter was found (equivalent to `--discard-untrimmed` in `cutadapt`). By default, not enabled. Requires `--adapter_threeprime` or `--adapter_fiveprime`.
- `--cut_end` number of nucleotides to be trimmed from 5' or 3' end of reads (equivalent to `-u` in `cutadapt`). Supply positive values for trimming from the 5' end, and negative values for trimming from the 3'end (default `0`, no residues are trimmed). 

**Important:**: This step is perfomed after adapter trimming, and after UMIs have been moved to the read header. Useful for libraries where non-templated nucleotides are part of the read and need trimming (e.g. template-switching, OTTR libraries).
- `--minimum_quality` cutoff value for trimming low-quality ends from reads (default: `10`)
- `--minimum_length` minimum read length after trimming (default: `20`)

#### Ribocutter options

[`Ribocutter`](https://github.com/Delayed-Gitification/ribocutter) is a tool for designing sgRNA templates to deplete unwanted abundant contaminants.

- `--skip_ribocutter` skips Ribocutter
- `--guide_number` number of guides to design (default: `50`)
- `--max_reads` maximum number of reads analysed (default: `1000000`)
- `--min_read_length` minimum read length threshold for reads to be analysed
- `--extra_ribocutter_args` string specifying additional arguments that will be appended to the `ribocutter` command

#### Read alignment options

- `--skip_premap` skips pre-mapping to common contaminant sequences
- `--bowtie2_args` allows users to input custom arguments for Bowtie2
- `--star_args` enables the input of specific arguments for STAR

The preset alignment settings for both STAR and Bowtie2 are optimized for standard ribo-seq analysis. Altering these arguments is generally not advised unless specific data requirements or unique analytical needs arise.


#### Gene-level quantification options

- `--strandedness` specifies the library strandedness (options: `forward`, `reverse` or `unstranded`) (Required)
- `--feature` specifies the feature to be summarised at gene-level (options: `exon` or `CDS`) (default: `exon`)

#### Ribo-seq quality control options

- `--skip_qc` skips mapping length analysis and generation of ribo-seq QC plots
- `--expected_length` expected read length range for QC summaries and plots, and for P-site identification unless overridden by `--psite_length_range` (default: `26:32`).

**Important:**  The `--expected_length` parameter does not filter reads based on this length range for any other analyses, including alignment, gene-level quantification or track data generation.

#### P-site identification and quantification options

P-sites are identified with [`riboWaltz`](https://github.com/LabTranslationalArchitectomics/riboWaltz/). It is strongly recommended to check the riboWaltz method to ensure the approach is suitable for your data. By default, the reads must be in length bins that satisfy periodicity to be used for P-site offset calculations. Additionally, the user can specify the following options:

- `--skip_psite` skips P-site identification and riboWaltz diagnostic plots
- `--psite_implementation` selects `r` (default, the established riboWaltz package) or `python` (a faster Python reimplementation of riboWaltz 1.2.0; speedup depends on the dataset). The Python option retains the original R diagnostic plots in a separate `PLOT_PSITE_QC` task, including plots of reads before filtering. Python writes compact plot inputs; the QC task uses riboWaltz's own plotting functions without rereading BAMs or full P-site tables. It verifies sample exclusion, offset values and length percentages against riboWaltz before publishing the plots. The QC task requests one CPU and 6 GB by default (`process_single`); Python workers are limited to the allocated identification-task CPUs. Both implementations support the offset methods below, transcript selections and genomic tracks. This is an opt-in alternative; performance depends on the data and includes the R QC task.

  MultiQC identifies the selected implementation in its P-site QC section. Its Software Versions table records Python, NumPy, pandas, pysam and the ported riboWaltz algorithm version under `IDENTIFY_PSITES`, with the original R/riboWaltz plotting dependencies separately under `PLOT_PSITE_QC`. Flow exposes diagnostic PDFs from both implementations.

  The P-site QC section lists every sample's filtering outcome, including samples with no read lengths passing the periodicity and length filters. If no samples pass, it remains visible with **P-site analysis skipped: no samples passed the filters.** This is a nonfatal outcome, so other analyses can finish. Filtering outcomes and retained lengths are also exported in `psite_filter_status.tsv` (sample-prefixed in per-sample mode).

- `--psite_per_sample` runs one P-site task per sample to reduce inference memory (default: `false`, all samples in one task). Offsets are inferred independently per sample in both modes; merging the combined coverage tables still requires memory.
- `--psite_transcripts` selects `representative` (default, including any custom `--transcript_info` selection) or `all_cds`. In `all_cds` mode, P-sites use every transcript observed in the transcriptome BAM that has an annotated CDS, regardless of transcript biotype, including NMD isoforms.
- `--expected_length` default read length range for P-site identification; also controls QC (default: `26:32`).
- `--psite_length_range` optional P-site-only range in `min:max` format. If unset, uses `--expected_length`, preserving existing behaviour. For example, `--expected_length 26:32 --psite_length_range 20:35` keeps QC at 26–32 nt and uses 20–35 nt for P-site analysis.
- `--periodicity_threshold` specifies the periodicity threshold for read lengths to be considered for P-site identification (default: `50`). Read lengths must pass both this threshold and the selected range, for either P-site method.
- `--psite_method` specifies method used for P-site offsets identification (options: `ribowaltz` (default) or `global_max_5end`).
     - For `ribowaltz` P-site offsets are defined using [`riboWaltz`](https://github.com/LabTranslationalArchitectomics/riboWaltz/).
     - For `global_max_5end` P-site offsets are defined by the distances between the first nucleotide of the translation initiation site and the nucleotide corresponding to the global maximum of the read length-specific 5'end profiles (the first step of the riboWaltz method). Compared to riboWaltz-defined offsets, only the 5' extremities of the reads are considered for calculation and no further offset correction is performed after read-length global maximum identification.
- `--exclude_start` specifies the number of nucleotides 3' from the start codon to be excluded from CDS P-site quantification (default: `42`, i.e. exclude the first 14 codons)
- `--exclude_end` specifies the number of nucleotides 5' from the stop codon to be excluded from CDS P-site quantification (default: `27`, i.e. exclude the last 9 codons)

- `--genomic_psite_coverage` exports strand-specific genomic P-site tracks from riboWaltz results (default: disabled). The existing `--genomic_codon_coverage` remains a supported alias; either flag enables the same outputs. Tracks use `--track_format` (`bigwig` by default, or `bedgraph`) and single-nucleotide resolution.

**Important:** P-sites and information are identified using transcriptomic coordinates. By default, a representative transcript is selected for each gene. The selection is based on the following hierarchy: CDS length > total length > number of exons > 5'UTR length > 3'UTR length. The selection is performed automatically by the pipeline using the information in the provided GTF file, and stored in `*.longest_cds.transcript_info.tsv`. The default representative transcript table can be overriden by the user by providing their own table with `--transcript_info` (see instructions above). Use `--psite_transcripts all_cds` to override this behaviour (see above).


#### Coverage tracks options

- `--bin_size` spcifies bin size for calculating coverage (i.e. the number of nt per bin). Bins are short consecutive counting windows of a defined size. (default: `1`)
- `--track_format` specifies output file type for read coverage and optional genomic P-site tracks (options: `bigwig`(default) or `bedgraph`). P-site tracks always use single-nucleotide resolution; `--bin_size` applies to read coverage only (not P-sites).

## Pipeline outputs

The pipeline outputs results in a number of folders:

```
.
├── annotation
├── preprocessed
├── fastqc
├── premapped
├── mapped
├── deduplicated
├── riboseq_qc
├── featurecounts
├── psites
├── coverage_tracks
├── ribocutter
├── multiqc
└── pipeline_info
```

### Files

- `annotation` contains information on the representative transcript per gene used for ribo-eq QC and P-site analyses, as well as bowtie2, STAR indexes and annotation files used by the pipeline
    - `*.longest_cds.transcript_info.tsv` TSV file with a single representative transcript for each gene, with information on CDS start, length and end
    - `bowtie2` and `star` folders with indexes used for aligning reads (if `--save_index` enabled)
- `preprocessed` contains reads pre-processed according to user settings for UMI extraction and trimming and filtering (if `--save_trimmed` enabled) and the corresponding logs. The `*.filtered.fastq.gz` files are used for downstream alignment steps. With `--cutadapt_first`, `*.adapter_trimmed.fastq.gz` still holds the UMIs; `*.trimmed.fastq.gz` contains UMI-extracted, quality-trimmed reads before `cut_end` and length filtering. Quality trimming is reported in `*.cutadapt_quality.log`.
- `fastqc` contains FastQC reports of pre-processed reads (`*.filtered.fastq.gz`)
- `premapped` contains  files from aligning reads to contaminants:
    - `*.bam` BAM format alignments to contaminants
    - `*.bam.seqs.gz` mapping locations and sequences of contaminant-mapped reads
    - `*.unmapped.fastq.gz` sequencing reads that did not map to the contaminants in FASTQ format
    - `*.premap.log` is the bowtie2 log file
- `mapped` contains files resulting from alignment to the genome and transcriptome:
    - `*.Aligned.sortedByCoord.out.bam` read alignments to the genome in BAM format
    - `*.Aligned.toTranscriptome.out.bam` read alignments to the transcriptome in BAM format
    - `*.Log.final.out` is the STAR log output file
- `deduplicated` contains files resulting after deduplication based on genomic or transcriptomic location and UMIs:
    - `*.genome.dedup.sorted.bam` UMI deduplicated alignments to the genome, in BAM format
    - `*.transcriptome.dedup.sorted.bam` UMI deduplicated alignments to the transcriptome in BAM format
- `riboseq_qc` contains QC plots informing on read and mapping lengths, frame, periodicity, signal around start and stop codons, contaminants content, duplication, fraction of useful (mapped to protein-coding transcripts) reads, proprtion of reads remaining after alignment steps etc and folders containing other QC results.
    - `*.qc_results.pdf` per-sample QC reports with specialised ribo-seq quality metrics stratified by read length
    - `qc_summary.pdf` combined QC report, including dominant frame percentages and dominant/least frame ratios for all three read length categories; selected single lengths are labelled on the percentage plot. The duplication panel is omitted when no deduplication percentages are available.
    - `*.qc_results.tsv.gz` and `qc_summary.tsv.gz` contain per-sample and combined QC summary metrics
    - `qc_tables` contains compressed TSV files with frame counts by read length and read length-specific distances from start and stop codons
    - `mapping_length_analysis` contains CSV files with number of raw and mapped reads by length:
        - `*.after_premap.csv` 
        - `*.before_dedup.csv` 
        - `*.after_dedup.csv`
    - `multiqc_tables` contains combined TSV files underlying the MultiQC plots.
    - `read_fate` contains sample-specific html files tracking read fate through the pipeline steps, a visualisation that helps understanding the yield of useful reads and troubleshooting.
    - `pca` contains PCA plots and rlog-normalised count tables. Only produced if 3 samples or more are analysed.
    - `rust_analysis` contains a local reimplementation of sequence-bias QC inspired by [RUST (O'Connor et al., 2016)](https://doi.org/10.1038/ncomms12915), using read-count-weighted codon frequencies. Each `<sample>.rust_analysis.pdf` has a corresponding `<sample>.rust_analysis.tsv` with `sample`, `length` (nt), `offset_nt`, `offset_codon` and `kld`; `<sample>.rust_lengths.tsv` records the CDS P-site observations used after subsampling and dominant-frame selection.
- `featurecounts` contains gene-level quantification of the UMI deduplicated alignments to the genome
- `psites` contains transcript-coordinate P-site results in both execution modes. Combined tables and `<sample_id>.psite.tsv.gz` are stored here. With `--psite_per_sample`, individual tables and diagnostic folders are under `<sample_id>/`, with sample-prefixed filenames in both task outputs and published results; otherwise diagnostic folders are directly under `psites`:
    - `psite_offset.tsv.gz` P-site offsets by sample and read length
    - `<sample_id>.psite.tsv.gz` per-read P-site information
    - `cds_coverage_psite.tsv.gz` and `cds_*nt_coverage_psite.tsv.gz` in-frame P-site counts over the full CDS and the window defined by `--exclude_start` and `--exclude_end`, for transcripts selected by `--psite_transcripts`
    - `codon_coverage_psite.tsv.gz` and `codon_coverage_rpf.tsv.gz` P-site and read counts per triplet across CDS and UTRs
    - `ribowaltz_qc/` and `offset_plot/` diagnostic plots and offset assignment plots (the latter for `--psite_method ribowaltz`). Offset plot filenames always include the sample and read length, e.g. `<sample_id>.27.pdf`. In the default mode these are under `offset_plot/<sample_id>/`; with `--psite_per_sample`, under `<sample_id>/offset_plot/`.
- `coverage_tracks` contains track files in BED and bigWig or bedGraph format
    - `psite` contains optional `<sample>.psites.forward/reverse.bigWig` or `.bedgraph` tracks and `<sample>.psites.mapping_stats.tsv` with read counts and excluded assignments (enabled by `--genomic_psite_coverage` or its alias `--genomic_codon_coverage`, in either execution mode).
    - `*.bigwig` UMI deduplicated genome coverage tracks in bigWig format
    - `*.bedgraph` UMI deduplicated genome coverage tracks in bedGraph format
    - `*.genome.dedup.bed.gz` UMI deduplicated alignments to the genome in BED format
    - `*.transcriptome.dedup.bed.gz` UMI deduplicated alignments to the transcriptomie in BED format
- `ribocutter` contains results of Ribocutter run on the pre-processed reads of minimum length defined by user, and minimum length of 23 nt, respectively
    - `*.csv` CSV files with the designed oligo sequences, their target sequence, the fraction of the library that each oligo targets and the total fraction of the library targeted by all oligos
    - `ribocutter.pdf` plot showing the estimated fraction of the library that is estimated to be targeted by the guides designed using Ribocutter
- `multiqc` contains a MultiQC report summarising the FastQC reports, pre-mapping and mapping logs, summarised ribo-seq QC metrics, and a native Software Versions table.
- `pipeline_info` contains consolidated software versions and the execution reports, traces and timelines generated by Nextflow:
    - `execution_report.html`
    - `execution_timeline.html`
    - `execution_trace.txt`
    - `software_versions.yml`: one consolidated list of runtime software versions, grouped by process in this file and the MultiQC table.

## Pre-download container images

When a Nextflow pipeline requires multiple Docker images, it can sometimes fail to pull them, leading to pipeline execution failures. In such scenarios, pre-downloading the container images to a designated location on your system can prevent this. 

Follow these steps to pre-download and cache the necessary images:
1. Identify the desired location on your system where you want to store the container images.
2. Set the `NXF_SINGULARITY_CACHEDIR` environment variable to point to this chosen location.
For example, you can add the following line to your shell profile or run script:

```
export NXF_SINGULARITY_CACHEDIR=/path/to/image/cache
```
3. Make sure you have `Singularity` installed. Please use the same version you intend to use for running the pipeline.
4. Run the code below to pre-download and cache the required Docker images:

```
#!/bin/sh

# A script to pre-download Singularity images required by iraiosub/riboseq-flow pipeline

# change dir to your NXF_SINGULARITY_CACHEDIR path
cd /path/to/image/cache

singularity pull iraiosub-nf-riboseq-0c0c3386.img docker://iraiosub/nf-riboseq@sha256:0c0c33861d533653fb8fe6091f247e302d68c1e9b55ee5f5faf46979a9750a4b
singularity pull iraiosub-nf-riboseq-qc-719e1879.img docker://iraiosub/nf-riboseq-qc@sha256:719e18799ff01b3071cb2187fcae78efaafe53faa604ca4a0bf224663f0cefba
singularity pull iraiosub-nf-riboseq-dedup-45a6f6e9.img docker://iraiosub/nf-riboseq-dedup@sha256:45a6f6e9a16a4b082e5cb9f2ebad554c60d64f744831cc762444bfd233c82f0a
```

### Authors and contact

riboseq-flow is written and maintained by Ira Iosub in Prof. Jernej Ule's lab at The Francis Crick Institute. It is based on a Snakemake pipeline in collaboration with its original author, Oscar Wilkins.
Contact email: `ira.iosub@crick.ac.uk`

### Citation policy
Please ensure the paper and Zenodo DOIs above are cited in any reuse, fork, or hosted implementation of this workflow.

### Issues and contributions

riboseq-flow is under active development by Ira Iosub. For queries related to the pipeline, raise an issue on GitHub.
If you are interested in building more functionality or want to get involved please reach out.

---

### Contributing guidelines

We welcome contributions to riboseq-flow.

If you wish to make an addition or change to the pipeline, please follow these steps:

1. Open an issue to detail the proposed fix or feature and select the appropriate label.
2. Fork this repo.
3. Create a new branch based on the `dev` branch, with a short, descriptive name e.g. `feat-colours` for making changes to a color palette.
4. Modify the code exclusively on this new branch and mention the relavant issue in the commit messages.
5. When your modifications are complete, submit a pull request to the `dev` branch describing the changes.
6. Request a review from iraiosub on your pull request.
7. The pull request will trigger a workflow execution on GitHub Actions for continuous integration (CI) of the pipeline.
This is designed to automatically test riboseq-flow whenever a pull request is made to the `main` or `dev` branches of the repository.
It ensures that the pipeline runs correctly in an Ubuntu environment, helping to catch any issues or errors early in the development process.
