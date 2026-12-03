# Shared riboWaltz diagnostic functions for the R and Python implementations.

plot_length_bins <- function(sample_name, df_list) {

  comparison_list <- list()
  comparison_list[["start_codon"]] <- df_list[[sample_name]][end5 <= cds_start & end3 >= cds_start]
  comparison_list[["whole_sample"]] <- df_list[[sample_name]]

  if(nrow(comparison_list[["start_codon"]]) == 0) {

    comparison_list <- list()
    comparison_list[["whole_sample"]] <- df_list[[sample_name]]

    rpf_list <- list("All" = c("whole_sample"))

    length_dist_split <-  rlength_distr(comparison_list,
                                        sample = rpf_list,
                                        multisamples = "average",
                                        plot_style = "split",
                                        colour = c("gray70"))

  } else {

    rpf_list <- list("Only_start" = c("start_codon"), "All" = c("whole_sample"))

    length_dist_split <-  rlength_distr(comparison_list,
                                        sample = rpf_list,
                                        multisamples = "average",
                                        plot_style = "split",
                                        colour = c("#699FC4", "gray70"))
  }

  length_dist_split.gg <- length_dist_split$plot +
    ggplot2::theme(plot.background = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_blank())


  ggplot2::ggsave(paste0(getwd(),"/ribowaltz_qc/", sample_name, ".length_bins_for_psite.pdf"), length_dist_split.gg, dpi = 400, width = 10, height = 5)

}


plot_metaheatmap <- function(name, df_list, annotation) {

  ends_heatmap <- rends_heat(df_list, annotation, sample = name,
                             cl = 100,
                             utr5l = 25, cdsl = 40, utr3l = 25)

  ends_heatmap.gg <- ends_heatmap$plot +
    ggplot2::ylim(20,45)

  ggplot2::ggsave(paste0(getwd(),"/ribowaltz_qc/", name, ".ends_heatmap.pdf"), ends_heatmap.gg, dpi = 400, width = 12, height = 8)

  return(ends_heatmap.gg)
}


save_metaprofile_psite_plot <- function(sample_name, plots_ls) {

  plot <- plots_ls[[sample_name]]
  ggplot2::ggsave(paste0(getwd(),"/ribowaltz_qc/", strsplit(sample_name, "plot_")[[1]][2], ".metaprofile_psite.pdf"), plot, dpi = 400, width = 12, height = 6) # save in wide format

}


plot_codon_usage <- function(sample_name, psite_info_ls, annotation.dt, fasta = NULL, gtf = NULL) {

  psite.ls <- psite_info_ls[sample_name]

  cu_barplot <- codon_usage_psite(psite.ls, annotation = annotation.dt, sample = sample_name,
                                        fasta_genome = TRUE,
                                        fastapath = fasta,
                                        gtfpath = gtf,
                                        frequency_normalization = FALSE)

  # plot <- plots_ls[[sample_name]]
  # cu_barplot.gg <- unlist(cu_barplot[!(names(cu_barplot) %in% c("dt", "plot_comparison")) ])

  cu_barplot.gg <-cu_barplot$plot +
    ggplot2::theme(plot.background = ggplot2::element_blank(),
                  panel.grid.minor = ggplot2::element_blank(),
                  panel.grid.major = ggplot2::element_blank())

  ggplot2::ggsave(paste0(getwd(),"/ribowaltz_qc/", sample_name, ".codon_usage.pdf"), cu_barplot.gg, dpi = 400, width = 10, height = 7)
}

exclude_samples <- function(sample_name, df_list) {

  sample_list <- list()
  exclude <- c()
  sample_list[["start_codon"]] <- df_list[[sample_name]][end5 <= cds_start & end3 >= cds_start]

  if(nrow(sample_list[["start_codon"]]) == 0) {
    message("No reads overlapping start codon. Removing sample from analysis.")

    exclude <- sample_name

  } else {

    message("This sample will not be excluded")
  }

  return(exclude)
}


plot_psite_diagnostics <- function(reads.ls, filtered_psite.ls, annotation.dt,
                                   min_length, max_length, per_sample, fasta = NULL, gtf = NULL) {
  # =========
  # Diagnostic plots
  # =========

  # Read lengths averaged across samples
  length_dist <- rlength_distr(reads.ls, sample = names(reads.ls), multisamples = "average", cl = 99)

  length_dist.gg <- length_dist$plot +
    ggplot2::theme(legend.position = "none", legend.title=ggplot2::element_blank()) +
    ggplot2::scale_fill_manual(values = "grey70") +
    ggplot2::scale_color_manual(values = "grey30") +
    ggplot2::theme(plot.background = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_blank())

  ggplot2::ggsave(paste0(getwd(), "/ribowaltz_qc/length_distribution.pdf"), length_dist.gg, dpi = 400)


  # Metaheatmaps: the abundance of the 5' and 3' extremity of reads mapping on and around the start and the stop codon of annotated CDSs, stratified by their length.
  ends_heatmap.gg.ls <- lapply(names(reads.ls), plot_metaheatmap, df_list = reads.ls, annotation = annotation.dt)

  # Ribosome profiling data should highlight the CDS of transcripts as the region with the higher percentage of reads.
  # To verify this property the function region_psite computes the percentage of P-sites falling in the three annotated transcript regions (5' UTR, CDS and 3' UTR). The bar plot of the resulting values includes a bar called "RNAs" displaying the expected read distribution from a random fragmentation of RNA.
  psite_region <- region_psite(filtered_psite.ls, annotation.dt)
  psite_region.gg <- psite_region$plot +
    ggplot2::theme(plot.background = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank()) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90))

  ggplot2::ggsave(paste0(getwd(), "/ribowaltz_qc/psite_region.pdf"), psite_region.gg, dpi = 400, width = 10)


  # A fundamental characteristic of ribosome profiling data is the trinucleotide periodicity of ribosome footprints along coding sequences.

  # Functions frame_psite_length and frame_psite show if, and to which extent, the identified P-sites results in codon periodicity on the CDS.
  # Both functions compute the percentage of P-sites falling in the three possible translation reading frames for 5’ UTRs, CDSs and 3’ UTRs with one difference:
  # frame_psite_length analyses all read lengths separately and generates a heatmap for each transcript region, while frame_psite processes all reads at once, returning three bar plots.

  frames_stratified <- frame_psite_length(filtered_psite.ls, region = "all", length_range = min_length:max_length)
  frames_stratified.gg <- frames_stratified$plot +
    ggplot2::scale_y_continuous(limits = c(min_length - 0.5, max_length + 0.5), breaks = seq(min(min_length + ((min_length) %% 2), max_length), max(min_length + ((min_length) %% 2), max_length),
                      by = max(2, floor((max_length - min_length) / 7))))

  ggplot2::ggsave(paste0(getwd(), "/ribowaltz_qc/frames_stratified.pdf"), frames_stratified.gg, dpi = 600, height = if (per_sample) 7 else 24, width = if (per_sample) 12 else 18)


  frames <- frame_psite(filtered_psite.ls, region = "all", length_range = min_length:max_length)
  frames.gg <- frames$plot +
    ggplot2::theme(plot.background = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_blank())

  ggplot2::ggsave(paste0(getwd(), "/ribowaltz_qc/frames.pdf"), frames.gg, dpi = 600, height = if (per_sample) 6 else 24, width = if (per_sample) 10 else 18)

  # Plots should show an enrichment of P-sites in the first frame on the coding sequence but not the UTRs, as expected for ribosome protected fragments from protein coding mRNAs.

  # Trinucleotide periodicity along coding sequences is provided by the function metaprofile_psite.
  # It generates metaprofiles (the merge of single, transcript-specific profiles) based on P-sites mapping around the start and the stop codon of annotated CDSs.
  metaprofile <- metaprofile_psite(filtered_psite.ls, annotation.dt, sample = names(filtered_psite.ls),
                                           utr5l = 25, cdsl = 40, utr3l = 25,
                                           plot_title = "sample.transcript")

  metaprofiles.gg.ls <- metaprofile[names(metaprofile) != "dt"]
  lapply(names(metaprofiles.gg.ls), save_metaprofile_psite_plot, plots_ls = metaprofiles.gg.ls)

  # Codon usage
  lapply(names(filtered_psite.ls), plot_codon_usage, psite_info_ls = filtered_psite.ls,
           annotation.dt = annotation.dt, fasta = fasta, gtf = gtf)
  invisible(NULL)
}
