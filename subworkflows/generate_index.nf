#!/usr/bin/env nextflow

// Specify DSL2
nextflow.enable.dsl=2

// include { BOWTIE2_BUILD } from '../modules/local/bowtie2.nf'
include { BOWTIE2_BUILD } from '../modules/nf-core/bowtie2/build/main'   
include { STAR_GENOMEGENERATE } from '../modules/nf-core/star/genomegenerate/main'
            
workflow GENERATE_REFERENCE_INDEX {

    take:
    smallrna_fasta
    genome_fasta
    genome_gtf


    main:
    ch_versions = Channel.empty()
    
    // Generate small RNA index, unless a pre-built one is supplied
    if(!params.skip_premap) {

        if (!params.bowtie2_index) {

            BOWTIE2_BUILD(smallrna_fasta)
            ch_versions = ch_versions.mix(BOWTIE2_BUILD.out.versions)
            contaminants_bowtie2_index = BOWTIE2_BUILD.out.index

        } else {

            bowtie2_index_dir = file(params.bowtie2_index, checkIfExists: true)
            if (!bowtie2_index_dir.isDirectory()) {
                error("--bowtie2_index must be a directory of Bowtie2 index files: ${params.bowtie2_index}")
            }
            contaminants_bowtie2_index = Channel.of( [ [:], bowtie2_index_dir ] )
        }

    } else {

        contaminants_bowtie2_index = Channel.empty()
    }
   
    // Generate genome index

    if (!params.star_index) {

        STAR_GENOMEGENERATE(genome_fasta.map{ it[1] }, genome_gtf.map{ it[1] })
        ch_versions = ch_versions.mix(STAR_GENOMEGENERATE.out.versions)
        genome_star_index = STAR_GENOMEGENERATE.out.index

    } else {

        genome_star_index = params.star_index
    }


    emit:

    contaminants_bowtie2_index
    genome_star_index
    versions = ch_versions


}