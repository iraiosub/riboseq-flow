nextflow.enable.dsl=2

include { DEDUPLICATE } from '../../subworkflows/dedup.nf'

workflow {
    // Two samples exercise metadata joins and reuse of the BAM inputs.
    ch_bams = Channel.of(
        tuple('sample1', file(params.bam), file(params.bai)),
        tuple('sample2', file(params.bam), file(params.bai))
    )
    DEDUPLICATE(ch_bams, ch_bams)
    DEDUPLICATE.out.dedup_genome_bam.view { id, bam, bai -> "GENOME_BAM: ${id} ${bam.name} ${bai.name}" }
    DEDUPLICATE.out.dedup_transcriptome_bam.view { id, bam, bai -> "TRANSCRIPTOME_BAM: ${id} ${bam.name} ${bai.name}" }
    DEDUPLICATE.out.dedup_genome_bed.view { id, bed -> "GENOME_BED: ${id} ${bed.name}" }
    DEDUPLICATE.out.dedup_transcriptome_bed.view { id, bed -> "TRANSCRIPTOME_BED: ${id} ${bed.name}" }
    DEDUPLICATE.out.dedup_genome_log.view { id, log -> "GENOME_LOG: ${id} ${log.name}" }
    DEDUPLICATE.out.versions.view { "VERSIONS: ${it}" }
}
