nextflow.enable.dsl=2
include { PREPARE_RIBOSEQ_REFERENCE } from '../../subworkflows/prepare_reference.nf'
include { PREMAP } from '../../modules/local/premap.nf'
workflow {
    PREPARE_RIBOSEQ_REFERENCE(file(params.fasta), file(params.gtf), file(params.contaminants_fasta))
    // Two samples, as in the pipeline: the index must be reusable across tasks.
    reads = Channel.of(tuple('s1', file(params.reads)), tuple('s2', file(params.reads)))
    PREMAP(reads, PREPARE_RIBOSEQ_REFERENCE.out.contaminants_bowtie2_index.collect())
    PREPARE_RIBOSEQ_REFERENCE.out.genome_fai.view { "FAI_USED: ${it.name}" }
}
