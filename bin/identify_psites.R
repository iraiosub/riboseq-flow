#!/usr/bin/env Rscript

# Calculation of optimal P-site offsets, diagnostic analysis and visual inspection of ribosome profiling data
# Author: Ira Iosub
# Usage: get_p_sites.R -b $bam_folder -g $gtf -f $fasta -l $length_range

# Apply before loading riboWaltz, including when this script is run directly.
# The launcher also sets these before R starts (needed for native libraries).
Sys.setenv(OMP_NUM_THREADS = "1", OMP_THREAD_LIMIT = "1",
           OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
           R_DATATABLE_NUM_THREADS = "1")
data.table::setDTthreads(1L)
message("[P-sites] loading riboWaltz; data.table threads=", data.table::getDTthreads())
suppressPackageStartupMessages(library(riboWaltz))
runtime_info <- capture.output({
  print(sessionInfo())
  print(Sys.getenv(c("OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "OPENBLAS_NUM_THREADS",
                     "MKL_NUM_THREADS", "R_DATATABLE_NUM_THREADS")))
  print(data.table::getDTthreads(verbose = TRUE))
})
writeLines(runtime_info, "psite_runtime.txt")
# stderr remains available in Flow even when a failed task publishes no files.
message(paste(runtime_info, collapse = "\n"))
# suppressPackageStartupMessages(library(optparse))

# =========
# Options and paths
# =========

# option_list <- list(make_option(c("-b", "--bam"), action = "store", type = "character", default=NA, help = "path to folder containing bam files"),
#                     make_option(c("-g", "--gtf"), action = "store", type = "character", default=NA, help = "GTF file"),
#                     make_option(c("-f", "--fasta"), action = "store", type = "character", default=NA, help = "genome FASTA file"),
#                     make_option(c("-l", "--length_range"), action = "store", type = "character", default="26:31", help = "string specifying the min and max length filter for RPFs, e.g.26:31"))
#
# opt_parser = OptionParser(option_list = option_list)
# opt <- parse_args(opt_parser)

options <- commandArgs(trailingOnly = TRUE)

bam_dir <- options[1]
gtf <- options[2]
fasta <- options[3]

# Filter out reads outside this length range for P-site indetification
length_range <- options[4]

# Filter out read lengths that below periodicity threshold for P-site indetification (good default = 50)
periodicity_thresh <- as.integer(options[5])

# P-site identification method
method <- options[6]
# Optionally exclude reads near either initiating or terminating ribosome which do not behave like elongating ribosomes. e.g. Ingolia CDS = +15th codon of the CDS to -10th codon of CDS
exclude_start <- as.numeric(options[7])
exclude_stop <- as.numeric(options[8])

longest_cds.df <- options[9]
per_sample <- isTRUE(as.logical(options[10]))
keep_read_names <- isTRUE(as.logical(options[11]))
transcript_scope <- if (length(options) >= 12) options[12] else "representative"

# Usage: Rscript --vanilla identify_psites.R bam_dir gtf fasta length_range

# Create folder for plots
dir.create("ribowaltz_qc")


export_psites <- function(name, df_list) {
  
  df <- df_list[[name]]
  df$sample <- name
  if ("read_name" %in% names(df)) {
    data.table::setcolorder(df, c(setdiff(names(df), "read_name"), "read_name"))
  }
  
  data.table::fwrite(df, paste0(getwd(), "/", name, ".psite.tsv.gz"), sep = "\t")
  return(df)
  
}


# Both implementations use the same package plotting functions and styling.
script_path <- sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())][1])
source(file.path(dirname(normalizePath(script_path)), "ribowaltz_qc.R"))

# =========
# Load data and prepare annotation
# =========

# Prepare annotation: for each transcript, obtain total length, 5'UTR, CDS and 3'UTR length, respectively.
message("[P-sites] create_annotation BEGIN")
annotation.dt <- create_annotation(gtf)
message("[P-sites] create_annotation END; rows=", nrow(annotation.dt))
message("[P-sites] annotation export BEGIN")
data.table::fwrite(annotation.dt, 
                   paste0(getwd(), "/", strsplit(gtf, "gtf")[[1]][1],"transcript_info.tsv.gz"),
                   sep = "\t")

message("[P-sites] annotation export END")

# Load BAM files

# We first define the "name_samples" character string vector as follow:
# Load BAM files
# bams <- list.files(bam_dir, pattern = ".transcriptome.dedup.sorted.bam")

bams <- as.list(strsplit(bam_dir, ",")[[1]])
name_of_bams <- lapply(bams, function(x) strsplit(basename(x), ".transcriptome.dedup.sorted.bam")[[1]][1])

# In case no UMIs were used
name_of_bams <- lapply(name_of_bams, function(x) strsplit(basename(x), ".Aligned.toTranscriptome.sorted.out.bam")[[1]][1])

names(name_of_bams) <- lapply(bams, function(x) strsplit(basename(x), ".bam")[[1]][1])
if (per_sample && length(options) >= 13) {
  stopifnot(length(bams) == 1)
  name_of_bams[] <- list(options[13])
}

# Get number of samples
sample_count <- length(bams)

# Preserve QNAMEs only for genomic tracks, using the same import filters as riboWaltz 1.2.0
read_bam_with_names <- function(bam, annotation) {
  alignments <- GenomicAlignments::readGAlignments(bam, use.names = TRUE)
  df <- data.table::as.data.table(alignments)
  df[, read_name := as.character(names(alignments))]
  if (anyNA(df$read_name) || any(df$read_name %in% c("", "*"))) {
    stop("Genomic P-site tracks require BAM read names")
  }
  df <- df[abs(qwidth - width) <= 5 & strand == "+" & seqnames %in% annotation$transcript,
           .(transcript = seqnames, end5 = start, end3 = end, length = width, read_name)]
  df[annotation, on = "transcript", c("cds_start", "cds_stop") := list(i.l_utr5 + 1, i.l_utr5 + i.l_cds)]
  df[cds_start == 1 & cds_stop == 0, cds_start := 0]
  data.table::setcolorder(df, c("transcript", "end5", "end3", "length", "cds_start", "cds_stop", "read_name"))
  return(df)
}

message("[P-sites] bamtolist BEGIN")

if (keep_read_names) {
  reads.ls <- lapply(bams, read_bam_with_names, annotation = annotation.dt)
  names(reads.ls) <- unlist(name_of_bams, use.names = FALSE)
} else {
  reads.ls <- bamtolist(bamfolder = getwd(),
                        annotation = annotation.dt,
                        name_samples = unlist(name_of_bams))
}

message("[P-sites] bamtolist END")

# Order named list alphabetically
reads.ls <- reads.ls[order(names(reads.ls))]

# Restrict to the selected transcript reference; all_cds includes every annotated CDS
tx <- data.table::fread(longest_cds.df)

reads.ls <- lapply(reads.ls, function(df, tx.df) {
  df <- df[df$transcript %in% unique(tx.df$transcript_id),]
  return(df)
}, tx.df = tx)

if (transcript_scope == "all_cds") {
  observed <- unique(unlist(lapply(reads.ls, function(df) as.character(df$transcript))))
  annotation.dt <- annotation.dt[transcript %in% observed & l_cds > 0]
  message("P-site transcript selection: all observed CDS-containing isoforms (", nrow(annotation.dt), " transcripts)")
}


# Get filtered reads: keep only the ones with periodicity evidence, periodicity_threshold = 50
filtered.ls <- length_filter(data = reads.ls,
                             length_filter_mode = "periodicity",
                             periodicity_threshold = periodicity_thresh)

# Additionally filter them by length
min_length <- as.integer(strsplit(length_range, ":")[[1]][1])
max_length <- as.integer(strsplit(length_range, ":")[[1]][2])

length_range <- min_length:max_length


# Remove sample if no reads left
filtered.ls <- Filter(function(x) dim(x)[1] > 0, filtered.ls)

filtered.ls <- length_filter(data = filtered.ls,
                             length_filter_mode = "custom",
                             length_range = min_length:max_length)

filtered.ls <- Filter(function(x) dim(x)[1] > 0, filtered.ls)

# Plot length bins used for P-site assignment
filtered_lengths <- lapply(filtered.ls, function(df) sort(unique(df$length)))
lapply(names(filtered.ls), plot_length_bins, df_list = filtered.ls)

# Filter out sample if no reads pass filtering, and stop analysis if no sample passes filering
exclude.ls <- lapply(names(filtered.ls), exclude_samples, df_list = filtered.ls)
filtered.ls <- filtered.ls[!names(filtered.ls) %in% exclude.ls]

filter_status <- data.table::rbindlist(lapply(names(reads.ls), function(sample) {
  retained <- filtered_lengths[[sample]]
  passed <- sample %in% names(filtered.ls)
  reason <- if (passed) "" else if (nrow(reads.ls[[sample]]) == 0) {
    "No reads remained after import and transcript selection."
  } else if (length(retained) == 0) {
    "No read lengths passed the periodicity and length filters."
  } else {
    "No reads overlapping the start codon after filtering."
  }
  if (!passed) message("P-site analysis skipped for ", sample, ": ", reason)
  data.table::data.table(sample = sample, status = if (passed) "passed" else "skipped",
                         reason = reason, retained_lengths = paste(retained, collapse = ","))
}))
data.table::fwrite(filter_status, "psite_filter_status.tsv", sep = "\t")

if (length(filtered.ls) == 0) {

  message("P-site analysis skipped: no samples passed the filters.")
  quit(save = "no", status = 0)
}



# =========
# Identify P-sites
# =========

# Identify the exact position of the ribosome P-site within
# each read, determined by the localisation of its first nucleotide

if (method == "global_max_5end") {
  
  message("P site offset = distance between the 1st nucleotide of the TIS and the nt corresponding to the global maximum found in the read length-specific 5' end profiles")
  
  psite_offset.dt <- psite(filtered.ls, flanking = 6, extremity = "5end", 
                           plot = FALSE, plot_format = "pdf")
  
  
  # Replace ribowaltz-corrected offsets with temporary offests
  psite_offset.dt$corrected_offset_from_5 <- psite_offset.dt$offset_from_5
  psite_offset.dt$corrected_offset_from_3 <- psite_offset.dt$offset_from_3

  data.table::fwrite(psite_offset.dt, paste0(getwd(), "/psite_offset.tsv.gz"), sep = "\t")

  
  # Update reads information according to the inferred P-sites
  filtered_psite.ls <- psite_info(filtered.ls, psite_offset.dt, site = "psite",
                                  fasta_genome = TRUE, refseq_sep = " ",
                                  fastapath = fasta,
                                  gtfpath = gtf)
  
} else if (method == "ribowaltz") {
  
  message("P site offset = defined by the ribowaltz method")
  
  # Compute P-site offsets: temporary and corrected
  psite_offset.dt <- psite(filtered.ls, flanking = 6, extremity = "auto", 
                           plot = TRUE, plot_format = "pdf")

  data.table::fwrite(psite_offset.dt, paste0(getwd(), "/psite_offset.tsv.gz"), sep = "\t")
  
  # Update reads information according to the inferred P-sites
  filtered_psite.ls <- psite_info(filtered.ls, psite_offset.dt, site = "psite",
                                  fasta_genome = TRUE, refseq_sep = " ",
                                  fastapath = fasta,
                                  gtfpath = gtf)

} else {
  
  stop("Incorrect P-site offset method option. Available options are 'global_max_5end` or 'rbowaltz'")
}


# Save psite info for each sample
lapply(names(filtered_psite.ls), export_psites, df_list = filtered_psite.ls)

# codon_coverage computes the number of read footprints or P-sites mapping on each triplet of annotated coding sequences and UTRs. 
# Such data can be exploited to generate occupancy profiles at codon resolution showing the abundance of RPFs along single transcripts

# This function computes transcript-specific codon coverages, defined as the number of either read footprints or P-sites mapping on each triplet of coding sequences and UTRs
codon_coverage_rpf.dt <- codon_coverage(filtered_psite.ls, psite = FALSE, annotation = annotation.dt)
codon_coverage_psite.dt <- codon_coverage(filtered_psite.ls, psite = TRUE, annotation = annotation.dt)

data.table::fwrite(codon_coverage_rpf.dt, paste0(getwd(),"/codon_coverage_rpf.tsv.gz"), sep = "\t")
data.table::fwrite(codon_coverage_psite.dt, paste0(getwd(),"/codon_coverage_psite.tsv.gz"), sep = "\t")

# Compute the number of P-sites mapping on annotated coding sequences or whole transcripts. 
# Such data can be used as starting point for downstream quantitative analyses (e.g. differential analyses) based on ribosome protected fragments

# By default, only in-frame P-sites falling in annotated coding sequences are considered and 
# no nucleotides at the beginning or at the end of the CDSs are excluded for restricting the analysis to a portion of the original coding sequences. 
# These settings can be modifyed through the parameters in_frame, start_nts and start_nts. 
# Moreover, the parameter whole_transcript specifies if whole transcripts should be considered instead of the annotated coding sequence

# All over the CDS
cds_coverage_psite.dt <- cds_coverage(filtered_psite.ls, annotation = annotation.dt)

# Compute the number of in-frame P-sites per coding sequences exluding
# the first 15 codons and the last 10 codons.
# exclude_start <- 14*3
# exclude_stop <- 9*3

cds_coverage_psite_window.dt <- cds_coverage(filtered_psite.ls, annotation = annotation.dt, start_nts = exclude_start, stop_nts = exclude_stop)

# Export CDS coverage tables
data.table::fwrite(cds_coverage_psite.dt, paste0(getwd(), "/cds_coverage_psite.tsv.gz"), sep = "\t")
data.table::fwrite(cds_coverage_psite_window.dt, paste0(getwd(), "/cds_","plus", exclude_start, "nt_minus", exclude_stop, "nt_coverage_psite.tsv.gz"), sep = "\t")


plot_psite_diagnostics(reads.ls, filtered_psite.ls, annotation.dt,
                       min_length, max_length, per_sample, fasta, gtf)
