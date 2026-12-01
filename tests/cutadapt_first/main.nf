nextflow.enable.dsl=2

include { PREPROCESS_READS } from '../../subworkflows/preprocess_reads.nf'

workflow {
    reads = Channel
        .fromPath(params.input)
        .splitCsv(header: true)
        .map { row -> [ row.sample, file(row.fastq, checkIfExists: true) ] }

    PREPROCESS_READS(reads)

    // What Ribocutter and the read fate tracking receive
    PREPROCESS_READS.out.trimmed_fastq.view { "TRIMMED: ${it[1].name}" }
    PREPROCESS_READS.out.logs.view { "LOGS: ${[it[1]].flatten().collect { log -> log.name }.sort().join(' ')}" }
}
