# Run from the repository root: Rscript tests/riboseq_qc/test_streaming.R
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(Rsamtools))
suppressPackageStartupMessages(library(data.table))

# Freeze the former read-selection/counting algorithm as the independent oracle.
legacy_info <- function(bam, info) {
  bam.df <- data.frame(scanBam(bam)) %>%
    mutate(rl = str_length(seq)) %>%
    dplyr::rename(transcript_id = rname) %>%
    inner_join(fread(info)) %>%
    filter(strand == "+")
  multi <- bam.df$qname[duplicated(bam.df$qname)]
  multi.df <- filter(bam.df, qname %in% multi)
  single.df <- anti_join(bam.df, multi.df, by = "qname")
  selected <- multi.df %>% group_by(qname) %>%
    slice_max(cds_length, with_ties = FALSE) %>% ungroup()
  bam.df <- rbind(single.df, selected) %>%
    mutate(distance_from_start = pos - cds_start,
           distance_from_end = pos - cds_end,
           frame = distance_from_start %% 3)
  stopifnot(nrow(bam.df) == n_distinct(bam.df$qname))
  list(
    frame = bam.df %>% group_by(frame, rl) %>% mutate(n = n()) %>%
      select(frame, read_length = rl, n) %>% unique() %>% ungroup(),
    start_dist = bam.df %>% group_by(rl, distance_from_start) %>% mutate(n = n()) %>%
      select(rl, distance_from_start, n) %>% unique() %>% ungroup(),
    end_dist = bam.df %>% group_by(rl, distance_from_end) %>% mutate(n = n()) %>%
      select(rl, distance_from_end, n) %>% unique() %>% ungroup(),
    length = bam.df %>% group_by(rl) %>% summarise(number_of_reads = n()),
    region = bam.df %>% mutate(region = case_when(pos < cds_start ~ "5UTR",
                                                pos > cds_end ~ "3UTR", TRUE ~ "CDS")) %>%
      group_by(region) %>% summarise(region_counts = n())
  )
}

for (expr in parse("bin/riboseq_qc.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% c("get_info_from_bam", "qc_stage")) eval(expr)
}
Sys.setenv(PATH = paste(normalizePath("bin"), Sys.getenv("PATH"), sep = .Platform$path.sep),
           RIBOSEQ_QC_THREADS = "3")
root <- tempfile("qc-regression-")
dir.create(root)
tryCatch({
  info <- tibble(transcript_id = paste0("tx", 1:6),
                 cds_start = c(100L, 140L, 80L, 100L, 120L, NA_integer_),
                 cds_end = c(300L, 600L, 540L, NA_integer_, NA_integer_, NA_integer_),
                 cds_length = c(200L, 460L, 460L, NA_integer_, NA_integer_, NA_integer_))
  info_path <- file.path(root, "info.tsv")
  fwrite(info, info_path, sep = "\t", na = "NA")
  header <- c("@HD\tVN:1.6", paste0("@SQ\tSN:", c(info$transcript_id, "other"), "\tLN:2000"))
  alignment <- function(name, tx, pos, length = 28L, flag = 0L, cigar = paste0(length, "M")) {
    paste(name, flag, tx, pos, 255, cigar, "*", 0, 0,
          if (length == 0) "*" else strrep("A", length),
          if (length == 0) "*" else strrep("I", length), sep = "\t")
  }
  set.seed(712)
  rows <- vapply(seq_len(700), function(i) alignment(
    sample(c(sprintf("q%04d", 1:400), "0001", "1", "_read", "aread", "Zread", "Aread"), 1),
    sample(c(info$transcript_id, "other"), 1), sample(1:900, 1),
    sample(c(3L, 8L, 19L, 26:35, 50L, 70L, 110L), 1),
    sample(c(0L, 0L, 16L, 256L, 2048L), 1)), character(1))
  rows <- c(rows,
    alignment('quoted"name', "tx1", 101L),
    alignment("missing_seq", "tx1", 100L, 0L, cigar = "28M"),
    alignment("unmapped", "*", 0L, 28L, flag = 4L, cigar = "*"),
    alignment("unmapped_with_reference", "tx1", 100L, 28L, flag = 4L, cigar = "*"),
    alignment("unmapped_reverse", "tx1", 100L, 28L, flag = 20L, cigar = "*"),
    alignment("indel", "tx1", 100L, 33L, cigar = "28M5I"),
    alignment("clipped", "tx1", 100L, 30L, cigar = "2S28M"),
    alignment("tie", "tx2", 101L), alignment("tie", "tx3", 800L),
    alignment("longest", "tx1", 99L), alignment("longest", "tx2", 602L),
    alignment("all_missing", "tx4", 300L), alignment("all_missing", "tx5", 300L))
  sam <- file.path(root, "reads.sam")
  writeLines(c(header, rows), sam)
  bam <- asBam(sam, file.path(root, "reads"), overwrite = TRUE, indexDestination = FALSE)
  compare <- function(bam, annotation, sizes = c(1L, 7L, 113L, 100000L)) {
    expected <- suppressMessages(legacy_info(bam, annotation))
    for (size in sizes) {
      actual <- get_info_from_bam(bam, annotation, yield_size = size)
      for (name in names(expected)) {
        if (!identical(as.data.frame(expected[[name]]), as.data.frame(actual[[name]]))) {
          message("Mismatch in ", name, " at yield_size ", size)
          print(all.equal(as.data.frame(expected[[name]]), as.data.frame(actual[[name]])))
          print(head(expected[[name]])); print(head(actual[[name]]))
          stop("Streamed table differs from original")
        }
      }
    }
  }
  compare(bam, info_path)
  Sys.setenv(RIBOSEQ_QC_READER = "r")
  compare(bam, info_path, c(1L, 7L, 113L, 25000L))
  Sys.unsetenv("RIBOSEQ_QC_READER")
  # Old dplyr's locale grouping, also available as a compatibility option today.
  options(dplyr.legacy_locale = TRUE)
  compare(bam, info_path, 37L)
  original_locale <- Sys.getlocale("LC_COLLATE")
  if (nzchar(suppressWarnings(Sys.setlocale("LC_COLLATE", "en_US.UTF-8")))) {
    compare(bam, info_path, 43L)
  }
  invisible(Sys.setlocale("LC_COLLATE", original_locale))
  options(dplyr.legacy_locale = NULL)
  # Duplicate annotation rows count as competing mappings, with join-order ties.
  fwrite(bind_rows(info, mutate(info[2, ], cds_start = 200L)), info_path, sep = "\t", na = "NA")
  suppressWarnings(compare(bam, info_path, 61L))
  # Natural joins also used shared annotation fields (e.g. strand and mapq).
  fwrite(mutate(info, strand = "+", mapq = 255L, rl = 28L,
                 gene_id = paste0("gene", seq_len(nrow(info)))),
         info_path, sep = "\t", na = "NA")
  compare(bam, info_path, 53L)
  # Empty BAMs, no annotation matches, and all missing CDS coordinates.
  writeLines(header, file.path(root, "empty.sam"))
  empty <- asBam(file.path(root, "empty.sam"), file.path(root, "empty"),
                 overwrite = TRUE, indexDestination = FALSE)
  compare(empty, info_path, 11L)
  fwrite(mutate(info, transcript_id = "no_match"), info_path, sep = "\t", na = "NA")
  compare(bam, info_path, 101L)
  fwrite(mutate(info, cds_start = NA_integer_, cds_end = NA_integer_),
         info_path, sep = "\t", na = "NA")
  compare(bam, info_path, 89L)
  # Decimal serialization must not merge distinct CDS values before selection.
  writeLines(c("transcript_id\tcds_start\tcds_end\tcds_length",
               "tx1\t100\t300\t200",
               "tx2\t140\t600\t460.0000000000001",
               "tx3\t80\t540\t460.0000000000002"), info_path)
  compare(bam, info_path, 47L)
  # dplyr keeps NaN and NA groups separate; infinities must also round-trip.
  writeLines(c("transcript_id\tcds_start\tcds_end\tcds_length",
               "tx1\tNaN\t300\t200", "tx2\tNA\t600\t460", "tx3\tInf\t540\t460"), info_path)
  compare(bam, info_path, 59L)
}, finally = unlink(root, recursive = TRUE))
cat("PASS: exact table values, types and order match the former R algorithm\n")
