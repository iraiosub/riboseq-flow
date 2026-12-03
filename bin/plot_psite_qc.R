#!/usr/bin/env Rscript

# Original riboWaltz 1.2.0 diagnostics for the Python implementation's tables.
Sys.setenv(OMP_NUM_THREADS = "1", OMP_THREAD_LIMIT = "1",
           OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
           R_DATATABLE_NUM_THREADS = "1")
data.table::setDTthreads(1L)
suppressPackageStartupMessages(library(riboWaltz))
script_path <- sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())][1])
source(file.path(dirname(normalizePath(script_path)), "ribowaltz_qc.R"))

read_qc_table <- function(path, ...) {
  # The pinned riboWaltz image has gzip but does not include R.utils.
  data.table::fread(cmd = paste("gzip -dc --", shQuote(path)), ...)
}

qc_dir <- commandArgs(trailingOnly = TRUE)[1]
settings <- data.table::fread(file.path(qc_dir, "settings.tsv"), colClasses = "character")
settings <- setNames(settings$value, settings$key)
samples <- data.table::fread(file.path(qc_dir, "samples.tsv"),
                            colClasses = c(sample = "character", bam = "character"))
annotation.dt <- read_qc_table(file.path(qc_dir, "annotation.tsv.gz"),
                              colClasses = c(transcript = "character"))
selected_tx <- annotation.dt[selected == 1L, transcript]
annotation.dt[, selected := NULL]
min_length <- as.integer(settings[["min_length"]])
max_length <- as.integer(settings[["max_length"]])
# riboWaltz 1.2.0's length plotting helper consults this variable in the caller's
# environment when selecting its axis range, as in identify_psites.R.
length_range <- min_length:max_length
per_sample <- identical(settings[["per_sample"]], "1")
method <- settings[["method"]]
dir.create("ribowaltz_qc", showWarnings = FALSE)

# Whole-sample diagnostics need the same pre-filter population as the R path.
bam_ids <- tools::file_path_sans_ext(samples$bam)
reads.ls <- bamtolist(getwd(), annotation.dt,
                      name_samples = setNames(samples$sample, bam_ids))
reads.ls <- reads.ls[order(names(reads.ls))]
reads.ls <- lapply(reads.ls, function(df) df[as.character(transcript) %in% selected_tx])
if (settings[["transcript_scope"]] == "all_cds") {
  observed <- unique(unlist(lapply(reads.ls, function(df) as.character(df$transcript))))
  annotation.dt <- annotation.dt[transcript %in% observed & l_cds > 0]
}

filtered.ls <- length_filter(reads.ls, length_filter_mode = "periodicity",
                             periodicity_threshold = as.integer(settings[["periodicity"]]))
filtered.ls <- Filter(function(df) nrow(df) > 0L, filtered.ls)
filtered.ls <- length_filter(filtered.ls, length_filter_mode = "custom",
                             length_range = min_length:max_length)
filtered.ls <- Filter(function(df) nrow(df) > 0L, filtered.ls)
lapply(names(filtered.ls), plot_length_bins, df_list = filtered.ls)
excluded <- lapply(names(filtered.ls), exclude_samples, df_list = filtered.ls)
filtered.ls <- filtered.ls[!names(filtered.ls) %in% excluded]
expected <- samples[passed == 1L, sample]
if (!setequal(names(filtered.ls), expected)) {
  stop("Python and riboWaltz QC disagree on the samples passing read filters")
}
if (!length(filtered.ls)) {
  message("No sample has reads passing filters for P-site identification. Stopping analysis.")
  quit(save = "no", status = 0)
}

filtered_psite.ls <- setNames(lapply(names(filtered.ls), function(sample) {
  path <- file.path(qc_dir, paste0(sample, ".psite.tsv.gz"))
  connection <- gzfile(path, "rt")
  header <- strsplit(readLines(connection, n = 1L), "\t", fixed = TRUE)[[1]]
  close(connection)
  character_cols <- intersect(c("transcript", "sample", "read_name"), header)
  df <- read_qc_table(path, colClasses = list(character = character_cols))
  if (nrow(df) != nrow(filtered.ls[[sample]]) || anyNA(df$sample) || any(df$sample != sample)) {
    stop("Python P-site table does not match the riboWaltz QC read population for ", sample)
  }
  df
}), names(filtered.ls))

# The package generates offset PDFs inside psite(). Check its results against the
# Python offsets so a plot cannot silently describe a different assignment.
offsets <- psite(filtered.ls, flanking = 6,
                 extremity = if (method == "ribowaltz") "auto" else "5end",
                 plot = method == "ribowaltz", plot_format = "pdf")
if (method == "global_max_5end") {
  offsets$corrected_offset_from_5 <- offsets$offset_from_5
  offsets$corrected_offset_from_3 <- offsets$offset_from_3
}
python_offsets <- read_qc_table(file.path(qc_dir, "psite_offset.tsv.gz"),
                               colClasses = c(sample = "character"))
columns <- c("sample", "length", "offset_from_5", "offset_from_3",
             "corrected_offset_from_5", "corrected_offset_from_3")
expected_offsets <- python_offsets[order(sample, length), ..columns]
actual_offsets <- offsets[order(sample, length), ..columns]
if (!isTRUE(all.equal(as.data.frame(expected_offsets), as.data.frame(actual_offsets),
                       check.attributes = FALSE, tolerance = 0))) {
  stop("Python offsets do not match riboWaltz 1.2.0; refusing mismatched QC plots")
}
rm(filtered.ls)
gc()
plot_psite_diagnostics(reads.ls, filtered_psite.ls, annotation.dt,
                       min_length, max_length, per_sample)
