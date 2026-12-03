#!/usr/bin/env Rscript

# riboWaltz 1.2.0 QC plots for the Python P-site step, drawn by riboWaltz's own functions from the small inputs
# identify_psites.py writes to PSITE_QC_DIR. The BAM and the full P-site tables are not read.
#
# Each riboWaltz function below only uses part of its input: reads on or near a start / stop codon, or the number
# of reads (P-sites) per length, region, frame or codon. So each function gets a table holding that part as it is
# in the full data, plus "filler" rows that can never fall in any window it looks at, so that every count, every
# percentage and every quantile it computes is the same as on the full data. The notes at each step say why.
#
#   plot_psite_qc.R QC_DIR

Sys.setenv(OMP_NUM_THREADS = "1", OMP_THREAD_LIMIT = "1",
           OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
           R_DATATABLE_NUM_THREADS = "1")
data.table::setDTthreads(1L)
suppressPackageStartupMessages(library(riboWaltz))
suppressPackageStartupMessages(library(data.table))
script_path <- sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())][1])
source(file.path(dirname(normalizePath(script_path)), "ribowaltz_qc.R"))

qc_dir <- commandArgs(trailingOnly = TRUE)[1]
read_qc_table <- function(name, ...) {
  # The pinned riboWaltz image has gzip but does not include R.utils.
  fread(cmd = paste("gzip -dc --", shQuote(file.path(qc_dir, name))), ...)
}
settings <- fread(file.path(qc_dir, "settings.tsv"), colClasses = "character")
settings <- setNames(settings$value, settings$key)
samples <- fread(file.path(qc_dir, "samples.tsv"), colClasses = c(sample = "character"))
samples <- samples[order(sample)]                       # reads.ls[order(names(reads.ls))]
annotation.dt <- read_qc_table("annotation.tsv.gz", colClasses = c(transcript = "character"))
lengths.dt <- read_qc_table("lengths.tsv.gz", colClasses = c(sample = "character"))
start_reads <- read_qc_table("start_codon_reads.tsv.gz", colClasses = c(sample = "character"))
end_reads <- read_qc_table("read_end_window_reads.tsv.gz", colClasses = c(sample = "character"))
min_length <- as.integer(settings[["min_length"]])
max_length <- as.integer(settings[["max_length"]])
# identify_psites.R sets this global before plotting, and rlength_distr() looks it up (exists("length_range")).
length_range <- min_length:max_length
per_sample <- identical(settings[["per_sample"]], "1")
method <- settings[["method"]]
dir.create("ribowaltz_qc", showWarnings = FALSE)

# A transcript that passes a function's own annotation filter, for rows that must count.
first_tx <- function(keep) annotation.dt[keep, transcript][1]
# Dummy rows must never match a real transcript, including in custom annotations.
filler_tx <- "filler"
while (filler_tx %in% annotation.dt$transcript) filler_tx <- paste0(filler_tx, "_")

# ---- filtered.ls: length_bins plots, sample exclusion, psite() offsets and offset plots ----
# Rows: the reads on the start codon (end5 <= cds_start <= end3), plus one filler row per other filtered read with
# its real length and end5 = 1, end3 = length, cds_start = cds_stop = 0. Filler rows are never on the start codon and
# never inside psite()'s windows (site_dist_end5 = 1 > 0 and > -flanking; site_dist_end3 = length > length - 2), so
# psite() finds the same reads around the start codon, and table(length) over all rows is the full length table.
filtered.ls <- setNames(lapply(samples[length_filters == 1L, sample], function(s) {
  ln <- lengths.dt[sample == s & filtered > start]
  rbind(start_reads[sample == s, .(transcript = "start", end5, end3, length, cds_start, cds_stop)],
        data.table(transcript = filler_tx, end5 = 1L, end3 = rep(ln$length, ln$filtered - ln$start),
                   length = rep(ln$length, ln$filtered - ln$start), cds_start = 0L, cds_stop = 0L))
}), samples[length_filters == 1L, sample])

lapply(names(filtered.ls), plot_length_bins, df_list = filtered.ls)
excluded <- lapply(names(filtered.ls), exclude_samples, df_list = filtered.ls)
filtered.ls <- filtered.ls[!names(filtered.ls) %in% excluded]
if (!setequal(names(filtered.ls), samples[passed == 1L, sample])) {
  stop("Python and riboWaltz QC disagree on the samples passing read filters")
}
if (!length(filtered.ls)) {
  message("No sample has reads passing filters for P-site identification. Stopping analysis.")
  quit(save = "no", status = 0)
}

offsets <- psite(filtered.ls, flanking = 6,
                 extremity = if (method == "ribowaltz") "auto" else "5end",
                 plot = method == "ribowaltz", plot_format = "pdf")
if (method == "global_max_5end") {
  offsets$corrected_offset_from_5 <- offsets$offset_from_5
  offsets$corrected_offset_from_3 <- offsets$offset_from_3
}
python_offsets <- read_qc_table("psite_offset.tsv.gz", colClasses = c(sample = "character"))
columns <- c("sample", "length", "total_percentage", "start_percentage", "offset_from_5", "offset_from_3",
             "corrected_offset_from_5", "corrected_offset_from_3")
if (!isTRUE(all.equal(as.data.frame(python_offsets[order(sample, length), ..columns]),
                      as.data.frame(offsets[order(sample, length), ..columns]),
                      check.attributes = FALSE, tolerance = 0))) {
  stop("Python offsets do not match riboWaltz 1.2.0 on the QC inputs; refusing mismatched QC plots")
}
kept <- names(filtered.ls)                              # filtered_psite.ls has the same samples in the same order
rm(filtered.ls)

# ---- reads.ls: length_distribution.pdf (rlength_distr, cl = 99) ----
# rlength_distr() only uses the length column, so one row per read with its length gives the same counts.
reads_len.ls <- setNames(lapply(samples$sample, function(s) {
  ln <- lengths.dt[sample == s]
  data.table(length = rep(ln$length, ln$all))
}), samples$sample)
length_dist <- rlength_distr(reads_len.ls, sample = names(reads_len.ls), multisamples = "average", cl = 99)
length_dist.gg <- length_dist$plot +
  ggplot2::theme(legend.position = "none", legend.title = ggplot2::element_blank()) +
  ggplot2::scale_fill_manual(values = "grey70") +
  ggplot2::scale_color_manual(values = "grey30") +
  ggplot2::theme(plot.background = ggplot2::element_blank(),
                 panel.grid.minor = ggplot2::element_blank(),
                 panel.grid.major = ggplot2::element_blank())
ggplot2::ggsave(paste0(getwd(), "/ribowaltz_qc/length_distribution.pdf"), length_dist.gg, dpi = 400)
rm(reads_len.ls)

# ---- reads.ls: <sample>.ends_heatmap.pdf (rends_heat, cl = 100, utr5l = 25, cdsl = 40, utr3l = 25) ----
# rends_heat() counts read ends within -25..40 nt of the start codon or -40..25 nt of the stop codon on transcripts
# with l_utr5 >= 25, l_cds > 82, l_utr3 >= 25: those reads are passed as they are. It also takes the 0% and 100%
# length quantiles (cl = 100), which are the shortest and longest read, over all reads: one filler row per read
# length present gives the same minimum and maximum, and filler rows are dropped by its transcript filter.
tx_heat <- first_tx(annotation.dt$l_utr5 >= 25 & annotation.dt$l_cds > 82 & annotation.dt$l_utr3 >= 25)
reads.ls <- setNames(lapply(samples$sample, function(s) {
  rbind(end_reads[sample == s, .(transcript = tx_heat, end5, end3, length, cds_start, cds_stop)],
        lengths.dt[sample == s, .(transcript = filler_tx, end5 = 0L, end3 = 0L, length, cds_start = 0L, cds_stop = 0L)])
}), samples$sample)
ends_heatmap.gg.ls <- lapply(names(reads.ls), plot_metaheatmap, df_list = reads.ls, annotation = annotation.dt)
rm(reads.ls)

# ---- filtered_psite.ls: P-site plots ----
psite_tab <- function(name) read_qc_table(name, colClasses = c(sample = "character"))
frames.dt <- psite_tab("psite_frames.tsv.gz")
regions.dt <- psite_tab("psite_regions.tsv.gz")
codons.dt <- psite_tab("psite_codons.tsv.gz")
meta.dt <- psite_tab("psite_metaprofile.tsv.gz")

# region_psite(): counts P-sites per region on transcripts with l_utr5 > 0, l_cds > 0, l_cds %% 3 == 0, l_utr3 > 0.
tx_region <- first_tx(annotation.dt$l_utr5 > 0 & annotation.dt$l_cds > 0 & annotation.dt$l_cds %% 3 == 0 &
                      annotation.dt$l_utr3 > 0)
region.ls <- setNames(lapply(kept, function(s) {
  r <- regions.dt[sample == s]
  data.table(transcript = tx_region, psite_region = rep(r$region, r$n))
}), kept)
psite_region <- region_psite(region.ls, annotation.dt)
psite_region.gg <- psite_region$plot +
  ggplot2::theme(plot.background = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank()) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90))
ggplot2::ggsave(paste0(getwd(), "/ribowaltz_qc/psite_region.pdf"), psite_region.gg, dpi = 400, width = 10)
rm(region.ls)

# frame_psite_length() / frame_psite(): count P-sites per length, region and frame (psite_from_start %% 3) on
# transcripts with a CDS. One row per P-site with its length, region and frame gives the same counts.
frame.ls <- setNames(lapply(kept, function(s) {
  f <- frames.dt[sample == s]
  data.table(transcript = "frame", length = rep(f$length, f$n), cds_start = 1, cds_stop = 1,
             psite_from_start = rep(f$frame, f$n), psite_region = rep(f$region, f$n))
}), kept)
frames_stratified <- frame_psite_length(frame.ls, region = "all", length_range = min_length:max_length)
frames_stratified.gg <- frames_stratified$plot +
  ggplot2::scale_y_continuous(limits = c(min_length - 0.5, max_length + 0.5), breaks = seq(min(min_length + ((min_length) %% 2), max_length), max(min_length + ((min_length) %% 2), max_length),
                    by = max(2, floor((max_length - min_length) / 7))))
ggplot2::ggsave(paste0(getwd(), "/ribowaltz_qc/frames_stratified.pdf"), frames_stratified.gg, dpi = 600, height = if (per_sample) 7 else 24, width = if (per_sample) 12 else 18)
frames <- frame_psite(frame.ls, region = "all", length_range = min_length:max_length)
frames.gg <- frames$plot +
  ggplot2::theme(plot.background = ggplot2::element_blank(),
                 panel.grid.minor = ggplot2::element_blank(),
                 panel.grid.major = ggplot2::element_blank())
ggplot2::ggsave(paste0(getwd(), "/ribowaltz_qc/frames.pdf"), frames.gg, dpi = 600, height = if (per_sample) 6 else 24, width = if (per_sample) 10 else 18)
rm(frame.ls)

# metaprofile_psite(utr5l = 25, cdsl = 40, utr3l = 25): counts P-sites within -25..40 nt of the start codon or
# -40..25 nt of the stop codon on transcripts with l_utr5 >= 25, l_cds >= 82, l_cds %% 3 == 0, l_utr3 >= 25:
# those P-sites are passed as they are. (Its read-length quantiles only feed a "length_range" title, not used here.)
tx_meta <- first_tx(annotation.dt$l_utr5 >= 25 & annotation.dt$l_cds >= 82 & annotation.dt$l_cds %% 3 == 0 &
                    annotation.dt$l_utr3 >= 25)
meta.ls <- setNames(lapply(kept, function(s) {
  meta.dt[sample == s, .(transcript = tx_meta, length, psite_from_start, psite_from_stop)]
}), kept)
metaprofile <- metaprofile_psite(meta.ls, annotation.dt, sample = names(meta.ls),
                                 utr5l = 25, cdsl = 40, utr3l = 25,
                                 plot_title = "sample.transcript")
metaprofiles.gg.ls <- metaprofile[names(metaprofile) != "dt"]
lapply(names(metaprofiles.gg.ls), save_metaprofile_psite_plot, plots_ls = metaprofiles.gg.ls)
rm(meta.ls)

# codon_usage_psite(frequency_normalization = FALSE): counts p_site_codon of in-frame CDS P-sites on transcripts
# with l_cds > 0, l_cds %% 3 == 0. With p_site_codon present and no normalisation it reads no genome or GTF.
tx_codon <- first_tx(annotation.dt$l_cds > 0 & annotation.dt$l_cds %% 3 == 0)
codon.ls <- setNames(lapply(kept, function(s) {
  cd <- codons.dt[sample == s]
  data.table(transcript = tx_codon, psite_from_start = 0, psite_region = "cds", p_site_codon = rep(cd$codon, cd$n))
}), kept)
lapply(names(codon.ls), plot_codon_usage, psite_info_ls = codon.ls, annotation.dt = annotation.dt)
invisible(NULL)
