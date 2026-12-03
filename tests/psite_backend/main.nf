nextflow.enable.dsl=2

include { IDENTIFY_PSITES; PLOT_PSITE_QC; MERGE_PSITE_TABLES; SUMMARISE_PSITE_QC } from '../../modules/local/ribowaltz'
include { MULTIQC } from '../../modules/local/multiqc'

workflow PSITE_BACKEND_TEST {
    if (!(params.psite_implementation in ['r', 'python'])) {
        error("--psite_implementation must be 'r' or 'python'")
    }
    samples = Channel.fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row -> tuple(row.sample, [file(row.bam, checkIfExists: true)]) }
    if (!params.psite_per_sample) {
        samples = samples.map { it[1] }.collect().map { tuple('all', it) }
    }
    IDENTIFY_PSITES(samples, file(params.gtf, checkIfExists: true),
                    file(params.fasta, checkIfExists: true), file(params.transcript_info, checkIfExists: true))
    versions = IDENTIFY_PSITES.out.versions
    if (params.psite_implementation == 'python') {
        PLOT_PSITE_QC(IDENTIFY_PSITES.out.qc_inputs)
        versions = versions.mix(PLOT_PSITE_QC.out.versions)
    }
    if (params.psite_per_sample) {
        MERGE_PSITE_TABLES(IDENTIFY_PSITES.out.psite_offset.mix(IDENTIFY_PSITES.out.coverage_tables).collect())
        versions = versions.mix(MERGE_PSITE_TABLES.out.versions)
    }
    SUMMARISE_PSITE_QC(IDENTIFY_PSITES.out.psites.flatten().collect().ifEmpty([]),
                       IDENTIFY_PSITES.out.filter_status.collect())
    MULTIQC(SUMMARISE_PSITE_QC.out.mqc.collect(),
            file(params.multiqc_config, checkIfExists: true),
            versions.mix(SUMMARISE_PSITE_QC.out.versions).collect())
}
