#!/usr/bin/env nextflow

// Specify DSL2
nextflow.enable.dsl=2

include { CUTADAPT; CUTADAPT_TRIM; CUTADAPT_CUT_FILTER } from '../modules/local/cutadapt.nf'
include { UMITOOLS_EXTRACT } from '../modules/local/umitools.nf'
include { CAT_FASTQ } from '../modules/nf-core/cat/fastq/main'

// reads.into { reads_raw; reads_trimmed }

workflow PREPROCESS_READS {

    take:
    reads

    main:
    ch_versions = Channel.empty()

    // Non-zero lengths select fixed-length UMI extraction in Cutadapt. Keep the
    // existing UMI-tools routes unchanged when both options are zero/unset.
    def cutadapt_umi_lengths
    try {
        cutadapt_umi_lengths = ['cutadapt_umi_5p', 'cutadapt_umi_3p'].collect { name ->
            def value = params.containsKey(name) ? params[name] : 0
            new BigDecimal(value.toString()).intValueExact()
        }
    } catch (Exception e) {
        error "--cutadapt_umi_5p and --cutadapt_umi_3p must be non-negative integers."
    }
    if (cutadapt_umi_lengths.any { it < 0 }) {
        error "--cutadapt_umi_5p and --cutadapt_umi_3p must be non-negative integers."
    }
    def cutadapt_umi = cutadapt_umi_lengths.any { it > 0 }
    if (cutadapt_umi && (!params.with_umi || !params.skip_umi_extract || params.skip_trimming)) {
        error "Cutadapt UMI extraction requires --with_umi --skip_umi_extract and trimming enabled (no --skip_trimming)."
    }
    if (cutadapt_umi && !(params['umi_separator']?.toString() ==~ /[A-Za-z0-9_.:-]+/)) {
        error "Cutadapt UMI extraction requires a non-empty --umi_separator containing only letters, digits, '_', '.', ':', or '-'."
    }

    // --cutadapt_first only changes the order of UMI extraction and adapter trimming, so both must be enabled
    cutadapt_first = params.cutadapt_first && params.with_umi && !params.skip_umi_extract && !params.skip_trimming
    if (params.cutadapt_first && !cutadapt_first) {
        if (cutadapt_umi) {
            log.warn "Cutadapt UMI extraction already trims adapters first; --cutadapt_first only changes the UMI-tools extraction order."
        } else {
            log.warn "--cutadapt_first has no effect unless both UMI extraction and trimming are enabled."
        }
    }

    // Without an adapter to look for, cutadapt would discard every read
    if (params.discard_untrimmed && !params.skip_trimming && !params.adapter_threeprime && !params.adapter_fiveprime) {
        error "--discard_untrimmed needs an adapter sequence (--adapter_threeprime or --adapter_fiveprime)."
    }

    // Merge sequencing runs of the same sample before any preprocessing.
    ch_fastq = reads.groupTuple().branch { sample_id, fastqs ->
        single: fastqs.size() == 1
        multiple: fastqs.size() > 1
    }
    CAT_FASTQ(ch_fastq.multiple.map { sample_id, fastqs ->
        [ [id: sample_id, single_end: true], fastqs ]
    })
    ch_reads = ch_fastq.single.map { sample_id, fastqs -> [ sample_id, fastqs[0] ] }
        .mix(CAT_FASTQ.out.reads.map { meta, fastq -> [ meta.id, fastq ] })
    ch_versions = ch_versions.mix(CAT_FASTQ.out.versions)
    ch_optional = ch_reads.map { sample_id, fastq -> [ sample_id, [] ] }

    if (cutadapt_first) {

        // Remove adapters first so 3' UMIs can be anchored to the trimmed end.
        // Record UMIs before quality trimming can remove barcode bases.
        // Extra cut_end bases and length filtering remain after UMI extraction.
        CUTADAPT_TRIM(ch_reads)
        UMITOOLS_EXTRACT(CUTADAPT_TRIM.out.trimmed_fastq)
        CUTADAPT_CUT_FILTER(UMITOOLS_EXTRACT.out.fastq)
        ch_versions = ch_versions.mix(CUTADAPT_TRIM.out.versions, UMITOOLS_EXTRACT.out.versions, CUTADAPT_CUT_FILTER.out.versions)

        trimmed_fastq = CUTADAPT_CUT_FILTER.out.trimmed_fastq
        cut_fastq = CUTADAPT_CUT_FILTER.out.cut_fastq
        fastq = CUTADAPT_CUT_FILTER.out.filtered_fastq
        logs = CUTADAPT_TRIM.out.log
            .join(CUTADAPT_CUT_FILTER.out.log)
            .map { sample_id, trim_log, cut_filter_logs -> [ sample_id, [ trim_log ] + cut_filter_logs ] }

    } else if (params.with_umi && !params.skip_umi_extract) {

        UMITOOLS_EXTRACT(ch_reads)
        ch_versions = ch_versions.mix(UMITOOLS_EXTRACT.out.versions)

        if (!params.skip_trimming) {

            CUTADAPT(UMITOOLS_EXTRACT.out.fastq)
            ch_versions = ch_versions.mix(CUTADAPT.out.versions)

            trimmed_fastq = CUTADAPT.out.trimmed_fastq
            cut_fastq = CUTADAPT.out.cut_fastq
            fastq = CUTADAPT.out.filtered_fastq
            logs = CUTADAPT.out.log
            
        }  else {
            // Trimming disabled, so all channels are the original reads with UMIs moved to the header
            trimmed_fastq = UMITOOLS_EXTRACT.out.fastq
            cut_fastq = UMITOOLS_EXTRACT.out.fastq
            fastq = UMITOOLS_EXTRACT.out.fastq
            logs = ch_optional
        }

    } else if (!params.with_umi && !params.skip_umi_extract) {

        error "The reads have no UMI, but UMI extract is enabled! Make sure you provide the appropriate UMI options."

    } else {

        // Skip UMI-extract 
        if (!params.skip_trimming) {

            CUTADAPT(ch_reads)
            ch_versions = ch_versions.mix(CUTADAPT.out.versions)
            trimmed_fastq = CUTADAPT.out.trimmed_fastq
            cut_fastq = CUTADAPT.out.cut_fastq
            fastq = CUTADAPT.out.filtered_fastq
            logs = CUTADAPT.out.log
            
        }  else {
            // Trimming and UMI extract disabled, so all channels are the original reads 
            trimmed_fastq = ch_reads
            cut_fastq = ch_reads
            fastq = ch_reads
            logs = ch_optional
        }
    }

    emit:

    trimmed_fastq
    cut_fastq
    fastq
    logs
    versions = ch_versions

}

