include { PREPROCESS_READS } from '../../subworkflows/preprocess_reads.nf'
include { MAPPING_LENGTH_ANALYSES } from '../../subworkflows/mapping_length_analyses.nf'

workflow {
    reads = Channel.fromPath(params.input)
        .splitCsv(header: true)
        .map { row -> [ row.sample, file(row.fastq, checkIfExists: true) ] }

    PREPROCESS_READS(reads)
    PREPROCESS_READS.out.fastq.view { sample_id, fastq -> "FASTQ: ${sample_id}\t${fastq}" }
    PREPROCESS_READS.out.logs.view { sample_id, logs -> "LOGS: ${sample_id}" }
    PREPROCESS_READS.out.versions.view { "VERSION: ${it}" }

    MAPPING_LENGTH_ANALYSES(Channel.empty(), PREPROCESS_READS.out.cut_fastq, Channel.empty(), Channel.empty())
    MAPPING_LENGTH_ANALYSES.out.after_dedup_length_analysis.view { sample_id, files -> "AFTER_DEDUP: ${sample_id}" }
    MAPPING_LENGTH_ANALYSES.out.after_premap_length_analysis.view { sample_id, files -> "AFTER_PREMAP: ${sample_id}" }
}
