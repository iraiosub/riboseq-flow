#!/usr/bin/env Rscript

# Script for QC analyses. Originally written by Oscar Wilkins.
# Modified by Ira Iosub 24.01.2023

# Diagnostic tracing is opt-in and never changes a scientific output.
qc_stage <- function(name, code) {
  path <- Sys.getenv("RIBOSEQ_QC_PROFILE")
  if (!nzchar(path)) return(force(code))
  event <- function(action) cat(sprintf("%.6f\t%d\t%s\t%s\n", as.numeric(Sys.time()),
                                       Sys.getpid(), name, action), file = path, append = TRUE)
  event("start")
  on.exit(event("end"))
  force(code)
}
qc_stage("load_data.table", suppressPackageStartupMessages(library(data.table)))
qc_stage("load_optparse", suppressPackageStartupMessages(library(optparse)))

# =========
# Options and paths
# =========

option_list <- list(make_option(c("-b", "--bam"), action = "store", type = "character", default=NA, help = "bam file"),
                    make_option(c("-t", "--transcript_info"), action = "store", type = "character", default=NA, help = "longest protein coding transcript details"),
                    make_option(c("-o", "--output_prefix"), action = "store", type = "character", default=NA, help = "prefix for output files"),
                    make_option(c("", "--after_premap"), action = "store", type = "character", default=NA, help = "after_premap length analysis csv file"),
                    make_option(c("", "--before_dedup"), action = "store", type = "character", default=NA, help = "before_dedup length analysis csv file"),
                    make_option(c("", "--after_dedup"), action = "store", type = "character", default=NA, help = "after_dedup length analysis csv file"),
                    make_option(c("", "--expected_length"), action = "store", type = "character", default=NA, help = "string specifying expected length range, in the format min:max"))

opt_parser = OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)


# Use the existing pysam dependency for ordinary transcript annotations. Keep
# Rsamtools/R's natural join for unusual shared keys or non-integer annotations.
get_info_from_bam <- function(bam, info, yield_size = 25000L) {
  info.df <- fread(info)
  scratch <- tempfile("riboseq-qc-", tmpdir = getwd())
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  threads <- suppressWarnings(as.integer(Sys.getenv("RIBOSEQ_QC_THREADS", "1")))
  if (is.na(threads) || threads < 1L) threads <- 1L

  helper <- Sys.which("riboseq_qc_tables.py")
  if (!nzchar(helper)) {
    script <- sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())][1])
    helper <- file.path(dirname(normalizePath(script)), "riboseq_qc_tables.py")
  }
  helper_args <- c(shQuote(scratch), "--threads", threads)
  if (packageVersion("dplyr") < "1.1.0" || isTRUE(getOption("dplyr.legacy_locale"))) {
    helper_args <- c(helper_args, "--collate", shQuote(Sys.getlocale("LC_COLLATE")))
  }
  run_helper <- function(input, extra = character()) {
    system2("python3", c(shQuote(helper), shQuote(input), helper_args, extra))
  }

  required <- c("transcript_id", "cds_start", "cds_end", "cds_length")
  shared <- c("qname", "flag", "strand", "pos", "qwidth", "mapq", "cigar",
              "mrnm", "mpos", "isize", "seq", "qual", "rl")
  integer_column <- function(x) is.integer(x) || (is.logical(x) && all(is.na(x)))
  standard <- !anyDuplicated(names(info.df)) && all(required %in% names(info.df)) && is.character(info.df$transcript_id) &&
    !any(shared %in% names(info.df)) &&
    all(vapply(info.df[, c("cds_start", "cds_end", "cds_length"), with = FALSE], integer_column, logical(1)))
  status <- 69L
  if (standard && Sys.getenv("RIBOSEQ_QC_READER", "auto") != "r") {
    annotation_path <- file.path(scratch, "annotation.tsv")
    fwrite(info.df[, required, with = FALSE], annotation_path, sep = "\t", na = "", nThread = threads)
    status <- qc_stage("python_reduce", run_helper(annotation_path, c("--bam", shQuote(bam))))
    # Exit 69 means the optional existing pysam dependency cannot be imported.
    # Scientific/data errors fail the task instead of silently changing readers.
    if (!status %in% c(0L, 69L)) stop("Disk-backed riboseq QC table generation failed")
  }

  if (status == 69L) {
    qc_stage("load_Rsamtools", suppressPackageStartupMessages(library(Rsamtools)))
    compact_path <- file.path(scratch, "alignments.tsv")
    file.create(compact_path)
    fields <- unique(c("qname", "rname", "strand", "pos", "seq",
                       intersect(names(info.df), scanBamWhat())))
    join_keys <- intersect(c(setdiff(fields, "rname"), "rl", "transcript_id"), names(info.df))
    annotation <- info.df[, unique(c(join_keys, "cds_start", "cds_end", "cds_length")), with = FALSE]
    if (standard) {
      setindexv(annotation, "transcript_id")
    } else {
      # Retain dplyr's coercion and NA matching for every other natural join.
      suppressPackageStartupMessages(library(dplyr))
      suppressPackageStartupMessages(library(stringr))
    }
    previous_threads <- setDTthreads(threads)
    on.exit(setDTthreads(previous_threads), add = TRUE)
    handle <- BamFile(bam, yieldSize = yield_size)
    open(handle)
    on.exit(if (isOpen(handle)) close(handle), add = TRUE)
    param <- ScanBamParam(what = fields)
    bam.df <- NULL
    repeat {
      chunk <- qc_stage("bam_read", scanBam(handle, param = param)[[1]])
      if (!length(chunk$qname)) break
      bam.df <- qc_stage("annotation_join", {
        if (standard) {
          valid <- which(chunk$strand == "+")
          reads <- data.table(qname = chunk$qname[valid],
                              transcript_id = as.character(chunk$rname[valid]),
                              pos = chunk$pos[valid], rl = BiocGenerics::width(chunk$seq)[valid])
          joined <- annotation[reads, on = "transcript_id", nomatch = 0L, allow.cartesian = TRUE]
          ds <- joined$pos - joined$cds_start
          de <- joined$pos - joined$cds_end
          region <- rep("CDS", nrow(joined))
          region[which(joined$pos > joined$cds_end)] <- "3UTR"
          region[which(joined$pos < joined$cds_start)] <- "5UTR"
          data.table(qname = joined$qname, cds_length = joined$cds_length, rl = joined$rl,
                      distance_from_start = ds, distance_from_end = de, frame = ds %% 3, region = region)
        } else {
          reads <- data.frame(chunk) %>% mutate(rl = str_length(seq)) %>%
            dplyr::rename(transcript_id = rname)
          inner_join(reads, annotation, by = intersect(names(reads), names(annotation))) %>%
            dplyr::filter(strand == "+") %>%
            transmute(qname, cds_length, rl, distance_from_start = pos - cds_start,
                      distance_from_end = pos - cds_end, frame = distance_from_start %% 3,
                      region = case_when(pos < cds_start ~ "5UTR", pos > cds_end ~ "3UTR", TRUE ~ "CDS"))
        }
      })
      qc_stage("tsv_write", {
        if (!standard) {
          # Preserve every bit before read selection/grouping, even for unusual
          # fractional annotations. Decimal TSV formatting can merge close ties.
          for (column in names(bam.df)) {
            x <- bam.df[[column]]
            if (is.double(x) && !inherits(x, "integer64")) {
              value <- sprintf("%a", x)
              value[is.na(x) & !is.nan(x)] <- ""
              bam.df[[column]] <- value
            }
          }
        }
        fwrite(bam.df, compact_path, sep = "\t", append = TRUE,
               col.names = FALSE, na = "", quote = "auto", nThread = threads)
      })
    }
    close(handle)
    rm(chunk, bam.df)
    invisible(gc())
    status <- qc_stage("python_reduce", run_helper(compact_path))
    if (status != 0L) stop("Disk-backed riboseq QC table generation failed")
  }
  read_table <- function(name) {
    classes <- switch(name,
      frame = c(frame = "numeric", read_length = "integer", n = "integer"),
      start_dist = c(rl = "integer", distance_from_start = if (is.double(info.df$cds_start)) "numeric" else "integer", n = "integer"),
      end_dist = c(rl = "integer", distance_from_end = if (is.double(info.df$cds_end)) "numeric" else "integer", n = "integer"),
      length = c(rl = "integer", number_of_reads = "integer"),
      region = c(region = "character", region_counts = "integer"))
    tibble::as_tibble(setDF(fread(file.path(scratch, paste0(name, ".tsv")),
                                 colClasses = classes, na.strings = "")))
  }
  list(frame = read_table("frame"), start_dist = read_table("start_dist"),
       end_dist = read_table("end_dist"), length = read_table("length"), region = read_table("region"))
}

# Get sample name
# actual_name <- str_remove(basename(opt$bam), "transcriptome.dedup.sorted.bam")
actual_name <- opt$output_prefix
message(paste0("Analysing ", actual_name))


riboseq_info <- get_info_from_bam(opt$bam, opt$transcript_info)

# Reporting starts after the BAM/database stage, so plotting packages do not
# remain resident alongside the BAM reader or database working set.
qc_stage("load_reporting", {
  suppressPackageStartupMessages(library(dplyr))
  suppressPackageStartupMessages(library(tidyr))
  suppressPackageStartupMessages(library(readr))
  suppressPackageStartupMessages(library(stringr))
  suppressPackageStartupMessages(library(ggplot2))
  suppressPackageStartupMessages(library(patchwork))
})
min_length <- str_split(opt$expected_length, ":")[[1]][1]
max_length <- str_split(opt$expected_length, ":")[[1]][2]


fwrite(riboseq_info$frame, paste0(actual_name, "_frame_qc.tsv.gz"), sep = "\t", row.names = FALSE)
fwrite(riboseq_info$start_dist, paste0(actual_name, "_start_dist_qc.tsv.gz"), sep = "\t", row.names = FALSE)
fwrite(riboseq_info$end_dist, paste0(actual_name, "_end_dist_qc.tsv.gz"), sep = "\t", row.names = FALSE)

# frame_colours = list(factor(0) = "#7cb5ec", factor(1) = "#434348", factor(2) = "#90ed7d")

p1 <- ggplot(riboseq_info$frame, aes(x = read_length, y = n, fill=factor(frame))) +
    geom_bar(stat="identity", position="dodge") +
    theme_classic() +
    scale_fill_discrete(name = "Frame") +
    scale_fill_manual(values = c("#7cb5ec","#434348","#90ed7d")) +
    # ggeasy::easy_add_legend_title("Frame") +
    xlim(NA, (as.numeric(max_length) + 8)) +
    ylab("Count") +
    xlab("Length (nt)") +
    guides(fill = guide_legend(title = "Frame")) 

p2 <- ggplot(riboseq_info$start_dist %>% filter(rl > (as.numeric(min_length) - 8) & rl < (as.numeric(max_length) + 8)) %>% dplyr::rename(Count = n), 
         aes(x = distance_from_start, y = rl, fill = Count)) +
    geom_raster() +
    xlim(-50, 50) +
    scale_fill_gradient(low = "white", high="black") +
    theme_classic() +
    ylab("Read length (nt)") +
    xlab("Distance of start of read from start codon (nt)") +
    ggtitle("Reads near start codon") 

p3 <- ggplot(riboseq_info$end_dist %>% filter(rl > (as.numeric(min_length) - 8) & rl < (as.numeric(max_length) + 8)) %>% dplyr::rename(Count = n), 
         aes(x = distance_from_end, y = rl, fill = Count)) +
    geom_raster() +
    xlim(-80, 20) +
    scale_fill_gradient(low = "white", high="black") +
    theme_classic() +
    ylab("Read length (nt)") +
    xlab("Distance of start of read from stop codon (nt)") +
    ggtitle("Reads near stop codon") 

riboseq_info$end_dist <- NULL

# =========
# Length analysis
# =========

original_fq <- read_csv(opt$before_dedup) %>%
  # dplyr::rename(length2 = length) %>%    # these steps were done because rGrGrG hadnt been removed
  # mutate(length = length2 - 3) %>%
  # dplyr::select(-length2) %>%
  dplyr::select(length, input_reads = n)

before_dedup <- read_csv(opt$before_dedup) %>%
  dplyr::select(length, mapped_uniquely_to_genome = n_bam)

# Plot length distribution in the adaptor trimmed and quality and length filtered fastq
# Compare that to useful length distr

fq_length_plot <- ggplot(original_fq, aes(x = length, y = input_reads)) +
  geom_bar(stat="identity") +
  xlim(0,70) +
  theme_classic() +
  ylab("Read count") +
  xlab("Length (nt)") +
  ggtitle("Input read length distribution")  

# Get number of useful reads for each length
useful_length.df <- riboseq_info$length

useful_length_plot <- ggplot(useful_length.df, aes(x = rl, y = number_of_reads)) +
  geom_bar(stat="identity", fill = "#746AB0") +
  xlim(0,70) +
  theme_classic() +
  ylab("Read count") +
  xlab("Length (nt)") +
  ggtitle("Useful read length distribution") 

length_plot <- fq_length_plot + useful_length_plot + plot_layout(ncol=1)

# Reformat length dataframe to export for MultiQC, read length distribution of starting reads
fq_length_mqc.df <- original_fq %>%
  mutate(sample = actual_name) %>%
  dplyr::rename(number_of_reads = input_reads) %>%
  dplyr::select(sample, length, number_of_reads) %>%
  mutate(length = paste0(length, "nt")) %>%
  pivot_wider(names_from = length, values_from = number_of_reads)

fwrite(fq_length_mqc.df, paste0(actual_name, "_fq_length_mqc.tsv"), sep = "\t", row.names = FALSE)

# Read length distribution of useful reads
useful_length_mqc.df <- useful_length.df %>%
  mutate(sample = actual_name) %>%
  dplyr::select(sample, rl, number_of_reads) %>%
  dplyr::rename(length = rl) %>%
  mutate(length = paste0(length, "nt")) %>%
  pivot_wider(names_from = length, values_from = number_of_reads)

fwrite(useful_length_mqc.df, paste0(actual_name, "_useful_length_mqc.tsv"), sep = "\t", row.names = FALSE)


# Regional distribution of useful reads
# Assign CDS or UTR based on relative position of the starts of useful reads to CDS start and ends
region_counts.df <- riboseq_info$region %>%
  mutate(sample = actual_name) %>%
  dplyr::select(sample, region, region_counts) %>%
  group_by(sample)

# Now reformat for multiqc
region_counts_mqc.df <- region_counts.df %>%
  complete(region = c("5UTR", "CDS", "3UTR"), fill = list(region_counts = 0)) %>%
  pivot_wider(names_from = region, values_from = region_counts)

fwrite(region_counts_mqc.df, paste0(actual_name, "_region_counts_mqc.tsv"), sep = "\t", row.names = FALSE)


# Start dist, reformat length dataframe to export for MultiQC
start_dist_mqc.df <- riboseq_info$start_dist %>%
  mutate(sample = actual_name) %>%
  dplyr::filter(distance_from_start <=50 & distance_from_start >= -50) %>%
  dplyr::filter(rl >= as.numeric(min_length) & rl <= as.numeric(max_length)) %>%
  group_by(sample, distance_from_start) %>%
  summarise(number_of_reads = sum(n)) %>%
  dplyr::select(sample, distance_from_start, number_of_reads) %>%
  mutate(distance_from_start = paste0(distance_from_start, "nt")) %>%
  pivot_wider(names_from = distance_from_start, values_from = number_of_reads)

fwrite(start_dist_mqc.df, paste0(actual_name, "_start_dist_mqc.tsv"), sep = "\t", row.names = FALSE)
riboseq_info$start_dist <- NULL

# Frames for MultiQC, summarised for the expected length range
expected_frame.df <- riboseq_info$frame %>%
  dplyr::filter(read_length >= as.numeric(min_length) & read_length <= as.numeric(max_length)) %>%
  group_by(frame) %>%
  summarise(number_of_reads = sum(n)) %>%
  complete(frame = 0:2, fill = list(number_of_reads = 0))

frame_mqc.df <- expected_frame.df %>%
  mutate(sample = actual_name) %>%
  dplyr::select(sample, frame, number_of_reads) %>%
  mutate(frame = paste0("frame ", frame)) %>%
  pivot_wider(names_from = frame, values_from = number_of_reads)

fwrite(frame_mqc.df, paste0(actual_name, "_frame_mqc.tsv"), sep = "\t", row.names = FALSE)

# Frame counts and periodicity for the most abundant useful read length (shortest in a tie)
most_abundant_length <- useful_length.df %>%
  dplyr::slice_max(number_of_reads, with_ties = FALSE) %>%
  pull(rl) %>%
  data.table::first()

most_abundant_frame.df <- riboseq_info$frame %>%
  dplyr::filter(read_length == most_abundant_length) %>%
  dplyr::select(frame, number_of_reads = n) %>%
  complete(frame = 0:2, fill = list(number_of_reads = 0))

expected_periodicity <- if (sum(expected_frame.df$number_of_reads) > 0) 100*max(expected_frame.df$number_of_reads) / sum(expected_frame.df$number_of_reads) else NA_real_
most_abundant_periodicity <- if (sum(most_abundant_frame.df$number_of_reads) > 0) 100*max(most_abundant_frame.df$number_of_reads) / sum(most_abundant_frame.df$number_of_reads) else NA_real_

# Most periodic expected length with at least 10% of the most abundant length's useful reads
# Break periodicity ties by abundance, then by shorter length
most_periodic_length.df <- riboseq_info$frame %>%
  group_by(read_length) %>%
  summarise(number_of_reads = sum(n), periodicity = 100*max(n) / sum(n)) %>%
  dplyr::filter(read_length >= as.numeric(min_length) & read_length <= as.numeric(max_length),
                number_of_reads >= 0.1*sum(most_abundant_frame.df$number_of_reads)) %>%
  dplyr::arrange(desc(periodicity), desc(number_of_reads), read_length) %>%
  dplyr::slice_head(n = 1)

most_periodic_length <- most_periodic_length.df %>% pull(read_length) %>% dplyr::first(default = NA_integer_)
most_periodic_periodicity <- most_periodic_length.df %>% pull(periodicity) %>% dplyr::first(default = NA_real_)

most_periodic_frame.df <- riboseq_info$frame %>%
  dplyr::filter(read_length == most_periodic_length) %>%
  dplyr::select(frame, number_of_reads = n) %>%
  complete(frame = 0:2, fill = list(number_of_reads = 0))

# Ratios are unavailable when the least abundant frame has no reads
expected_frame_ratio <- if (min(expected_frame.df$number_of_reads) > 0) max(expected_frame.df$number_of_reads) / min(expected_frame.df$number_of_reads) else NA_real_
most_abundant_frame_ratio <- if (min(most_abundant_frame.df$number_of_reads) > 0) max(most_abundant_frame.df$number_of_reads) / min(most_abundant_frame.df$number_of_reads) else NA_real_
most_periodic_frame_ratio <- if (min(most_periodic_frame.df$number_of_reads) > 0) max(most_periodic_frame.df$number_of_reads) / min(most_periodic_frame.df$number_of_reads) else NA_real_


# =========
# Premapping
# =========

name_colours <- c("input_reads" = "#8ed5d9", "not_premapped" = "#d9b88e", "mapped_uniquely_to_genome" = "#d98eaf")

if (!is.na(opt$after_premap)) {
# if (basename(opt$after_premap) != "optional.txt") {

  after_premap <- read_csv(opt$after_premap) %>%
  dplyr::select(length, not_premapped = n)

  rRNA_df <- inner_join(original_fq, after_premap) %>%
  mutate(perc_rRNA = 100-100*not_premapped/input_reads)

  rRNA_plot <- ggplot(rRNA_df,
                    aes(x = length, y = perc_rRNA)) +
  geom_bar(stat="identity", position = "dodge") +
  theme_classic() +
  # ggpubr::theme_pubr() +
  xlim(19, as.numeric(max_length) + 30) +
  ylab("% Contaminants") +
  xlab("Length (nt)") +
  ggtitle("Proportion of contaminants")

  mapping_df <- inner_join(original_fq, after_premap) %>%
    inner_join(before_dedup) %>%
    mutate(total = 100*mapped_uniquely_to_genome/input_reads,
            ignoring_rRNA = 100*mapped_uniquely_to_genome/not_premapped) %>%
    dplyr::select(length, total, ignoring_rRNA) %>%
    pivot_longer(-length)

  mapping_df2 <- inner_join(original_fq, after_premap) %>%
    inner_join(before_dedup) %>%
    pivot_longer(-length)

  mapping_plot <- ggplot(mapping_df2 %>% filter(length < as.numeric(max_length) + 20) %>%
    # drop_na(value) %>%
    dplyr::filter(name != "input_reads"), aes(x = length, y = value, fill = name)) +
    geom_bar(stat="identity", position="dodge", na.rm = T) +
    scale_fill_manual(values = name_colours) +
    theme_classic() +
    ylab("Read count") +
    xlab("Length (nt)") +
    ggtitle("Premapping vs mapping") +
    theme(legend.position = "none", legend.title=element_blank()) +
    # ggeasy::easy_remove_legend() +
    scale_y_log10() +
    expand_limits(y=1)
    # annotate(geom = "rect", xmin = 26, xmax = 31, ymin = -Inf, ymax = Inf, alpha = .1, color = "black", linetype = "dashed", fill = "black")

  premapping_plot <- ggplot(mapping_df2 %>% filter(length < as.numeric(max_length) + 20) %>%
    dplyr::filter(name != "mapped_uniquely_to_genome"), aes(length, y = value, fill = name)) +
    geom_bar(stat="identity", position="dodge") +
    scale_fill_manual(values = name_colours) +
    theme_classic() +
    ylab("Read count") +
    xlab("Length (nt)") +
    ggtitle("Original vs premapping") +
    # ggeasy::easy_remove_legend() +
    theme(legend.position = "bottom", legend.direction = "horizontal", legend.title=element_blank(), legend.text = element_text(size=6)) +
    scale_y_log10()+
    expand_limits(y=1)
    # annotate(geom = "rect", xmin = 26, xmax = 31, ymin = -Inf, ymax = Inf, alpha = .1, color = "black", linetype = "dashed", fill = "black")

  # ggplot(mapping_df %>% filter(length<50), aes(x = length, y = value, fill = name)) +
  #   geom_bar(stat="identity", position="dodge")

} else {

  # rRNA_plot <- mapping_plot <- premapping_plot <- ggplot() + theme_void()
  rRNA_plot  <- ggplot() + theme_void() + ggtitle("rRNA %") + geom_text(aes(0,0,label='N/A'))
  mapping_plot  <- ggplot() + theme_void() + ggtitle("Premapping vs mapping") + geom_text(aes(0,0,label='N/A'))
  premapping_plot <- ggplot() + theme_void() + ggtitle("Original vs mapping") + geom_text(aes(0,0,label='N/A'))

}

# =========
# Duplication
# =========

# If UMIs were used, calculate the proportion of duplicated reads within the expected RPF length range
# if (!is.null(opt$after_dedup)) {
# if(basename(opt$after_dedup) != "optional.txt") {
if(!is.na(opt$after_dedup)) {

  after_dedup <- read_csv(opt$after_dedup) %>%
    dplyr::select(length, after_dedup_bam = n)

  duplicate_df <- inner_join(before_dedup, after_dedup) %>%
    mutate(perc_duplicates = 100*(mapped_uniquely_to_genome-after_dedup_bam)/mapped_uniquely_to_genome)

  # Filter based on expected RPF length 
  duplication_summary <- duplicate_df %>%
    dplyr::filter(length >= as.numeric(min_length) & length <= as.numeric(max_length))
  
  # This is the percentage reported in the ribo-seq summary
  duplication_perc <- 100- 100*sum(duplication_summary$after_dedup_bam) / sum(duplication_summary$mapped_uniquely_to_genome) 

  duplication_plot <- ggplot(duplicate_df %>% filter(length >= as.numeric(min_length) & length <= as.numeric(max_length)), 
        aes(x = length, y = perc_duplicates)) +
  geom_bar(stat="identity", position="dodge") +
  ylab("% Duplicates") +
  xlab("Length (nt)") +
  theme_classic() +
  ggtitle("Duplication")

} else {

  duplication_plot <- ggplot() + theme_void() + ggtitle("Duplication") + geom_text(aes(0,0,label='N/A'))
  duplication_perc <- NA
}


# =========
# Useful reads
# =========

# Useful reads are defined as reads mapping to protein coding/number of preprocessed reads
useful_read_n <- sum(useful_length.df$number_of_reads)
useful_read_perc <- 100*useful_read_n / sum(original_fq$input_reads)
useful_df <- data.frame(x = "", y = useful_read_perc,
                        useful_read_n = useful_read_n)

# Proprtion of uniquely mapped reads to reppresentative pcoding transcripts ie useful reads that are of expected read length
tx_map_expected_length_count <- useful_length.df %>%
  filter(rl >= min_length & rl <= max_length) %>%
  summarise(n = sum(number_of_reads)) %>%
  pull(n)
tx_map_expected_length_perc <- 100*tx_map_expected_length_count / useful_read_n

summary_df <- useful_df %>%
  mutate(name = actual_name,
          duplication = duplication_perc,
          expected_length = opt$expected_length,
          percent_expected_length = tx_map_expected_length_perc,
          expected_length_n = tx_map_expected_length_count,
          expected_periodicity = expected_periodicity,
          most_abundant_length = most_abundant_length,
          most_abundant_length_in_expected_range = most_abundant_length >= as.numeric(min_length) & most_abundant_length <= as.numeric(max_length),
          most_abundant_periodicity = most_abundant_periodicity,
          most_abundant_frame_0 = most_abundant_frame.df$number_of_reads[most_abundant_frame.df$frame == 0],
          most_abundant_frame_1 = most_abundant_frame.df$number_of_reads[most_abundant_frame.df$frame == 1],
          most_abundant_frame_2 = most_abundant_frame.df$number_of_reads[most_abundant_frame.df$frame == 2],
          most_periodic_length = most_periodic_length,
          most_periodic_periodicity = most_periodic_periodicity,
          most_periodic_frame_0 = most_periodic_frame.df$number_of_reads[most_periodic_frame.df$frame == 0],
          most_periodic_frame_1 = most_periodic_frame.df$number_of_reads[most_periodic_frame.df$frame == 1],
          most_periodic_frame_2 = most_periodic_frame.df$number_of_reads[most_periodic_frame.df$frame == 2],
          expected_frame_ratio = expected_frame_ratio,
          most_abundant_frame_ratio = most_abundant_frame_ratio,
          most_periodic_frame_ratio = most_periodic_frame_ratio)


# Customise sub-title based on whether UMIs were used or not
# if(basename(opt$after_dedup) != "optional.txt") {
if(!is.na(opt$after_dedup)) {
  useful_plot_subtitle <- "UMI-deduplicated reads mapped\nuniquely to coding transcripts"
} else {

  useful_plot_subtitle <- "Reads mapped\nuniquely to longest CDS transcripts"    
}

useful_plot <- ggplot(useful_df, aes(x= x, y = y)) +
  geom_bar(stat="identity", fill = "#746AB0") +
  theme_classic() +
  ggtitle("% Useful reads", useful_plot_subtitle) +
  xlab("") +
  ylab("Proportion (%)")

# Pull together plots
fig <- ((p1 + ggtitle(paste("Sample:", actual_name),
  paste0("Most abundant length: ", most_abundant_length, " nt (dominant frame: ", round(most_abundant_periodicity, 1), "%)\n",
         "Most periodic expected length: ", most_periodic_length, " nt (dominant frame: ", round(most_periodic_periodicity, 1), "%)\n",
         "Dominant / least frame: expected lengths = ", round(expected_frame_ratio, 2),
         "; most abundant = ", round(most_abundant_frame_ratio, 2),
         "; most periodic = ", round(most_periodic_frame_ratio, 2))) | useful_plot) +  plot_layout(widths = c(3, 1))) / (p2|p3) /
  (length_plot | rRNA_plot) /
  (premapping_plot | mapping_plot | duplication_plot)

# Save results
qc_stage("pdf", ggsave(paste0(actual_name, ".qc_results.pdf"), plot = fig, dpi = 300, height = 18, width = 12))
fwrite(summary_df, paste0(actual_name, ".qc_results.tsv.gz"), sep = "\t", row.names = FALSE)

