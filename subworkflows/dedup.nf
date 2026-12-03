#!/usr/bin/env nextflow

// Specify DSL2
nextflow.enable.dsl=2

include { UMITOOLS_DEDUPLICATE as DEDUPLICATE_GENOME } from '../modules/local/umitools.nf' addParams(dedup_mode: params.dedup_genome)
include { UMITOOLS_DEDUPLICATE as DEDUPLICATE_TRANSCRIPTOME } from '../modules/local/umitools.nf' addParams(dedup_mode: params.dedup_transcriptome)
include { UMICOLLAPSE as UMICOLLAPSE_GENOME } from '../modules/nf-core/umicollapse/main'
include { UMICOLLAPSE as UMICOLLAPSE_TRANSCRIPTOME } from '../modules/nf-core/umicollapse/main'
include { UMICOLLAPSE_SORT as UMICOLLAPSE_SORT_GENOME } from '../modules/local/umicollapse.nf'
include { UMICOLLAPSE_SORT as UMICOLLAPSE_SORT_TRANSCRIPTOME } from '../modules/local/umicollapse.nf'

// Remove duplicate reads from BAM file based on UMIs

workflow DEDUPLICATE {

    take:
    genome_bam
    transcriptome_bam

    main:

    if (params.umi_dedup_tool == 'umicollapse') {
        // Adapt the pipeline's sample IDs to nf-core metadata; both inputs are
        // already coordinate-sorted and indexed by MAP.
        UMICOLLAPSE_GENOME(
            genome_bam.map { sample_id, bam, bai ->
                tuple([id: sample_id, single_end: true, dedup_mode: params.dedup_genome], bam, bai)
            },
            'bam'
        )
        UMICOLLAPSE_TRANSCRIPTOME(
            transcriptome_bam.map { sample_id, bam, bai ->
                tuple([id: sample_id, single_end: true, dedup_mode: params.dedup_transcriptome], bam, bai)
            },
            'bam'
        )

        // Keep the existing sorted BAM/index, BED and read-fate log interface.
        UMICOLLAPSE_SORT_GENOME(UMICOLLAPSE_GENOME.out.bam.join(UMICOLLAPSE_GENOME.out.log))
        UMICOLLAPSE_SORT_TRANSCRIPTOME(UMICOLLAPSE_TRANSCRIPTOME.out.bam.join(UMICOLLAPSE_TRANSCRIPTOME.out.log))
        ch_genome_bam = UMICOLLAPSE_SORT_GENOME.out.dedup_bam
        ch_genome_bed = UMICOLLAPSE_SORT_GENOME.out.dedup_bed
        ch_genome_log = UMICOLLAPSE_SORT_GENOME.out.log
        ch_transcriptome_bam = UMICOLLAPSE_SORT_TRANSCRIPTOME.out.dedup_bam
        ch_transcriptome_bed = UMICOLLAPSE_SORT_TRANSCRIPTOME.out.dedup_bed
        ch_versions = UMICOLLAPSE_GENOME.out.versions.mix(UMICOLLAPSE_TRANSCRIPTOME.out.versions,
            UMICOLLAPSE_SORT_GENOME.out.versions, UMICOLLAPSE_SORT_TRANSCRIPTOME.out.versions)
    } else if (params.umi_dedup_tool == 'umitools') {
        DEDUPLICATE_GENOME(genome_bam)
        DEDUPLICATE_TRANSCRIPTOME(transcriptome_bam)
        ch_genome_bam = DEDUPLICATE_GENOME.out.dedup_bam
        ch_genome_bed = DEDUPLICATE_GENOME.out.dedup_bed
        ch_genome_log = DEDUPLICATE_GENOME.out.log
        ch_transcriptome_bam = DEDUPLICATE_TRANSCRIPTOME.out.dedup_bam
        ch_transcriptome_bed = DEDUPLICATE_TRANSCRIPTOME.out.dedup_bed
        ch_versions = DEDUPLICATE_GENOME.out.versions.mix(DEDUPLICATE_TRANSCRIPTOME.out.versions)
    } else {
        error("--umi_dedup_tool must be 'umitools' or 'umicollapse'")
    }

    emit:

    // Genome dedup
    dedup_genome_bam = ch_genome_bam
    dedup_genome_bed = ch_genome_bed
    dedup_genome_log = ch_genome_log

    // Transcriptome dedup
    dedup_transcriptome_bam = ch_transcriptome_bam
    dedup_transcriptome_bed = ch_transcriptome_bed
    versions = ch_versions

}
