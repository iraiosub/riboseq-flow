#!/usr/bin/env nextflow

// Specify DSL2
nextflow.enable.dsl=2

process PREMAP {

    tag "${sample_id}"
    label 'process_medium'
    label 'process_low_memory'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:a0ffedb52808e102887f6ce600d092675bf3528a-0' :
        'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:a0ffedb52808e102887f6ce600d092675bf3528a-0' }"
    
    publishDir "${params.outdir}/premapped", pattern: "*.bam", mode: 'copy', overwrite: true
    publishDir "${params.outdir}/premapped", pattern: "*.bam.seqs.gz", mode: 'copy', overwrite: true
    publishDir "${params.outdir}/premapped", pattern: "*.unmapped.fastq.gz", mode: 'copy', overwrite: true
    publishDir "${params.outdir}/premapped", pattern: "*.premap.log", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(reads)
    tuple val(meta), path(smallrna_index)
    

    output:
    tuple val(sample_id), path("*.bam"), emit: premapped_bam
    tuple val(sample_id), path("*.seqs.gz"), emit: seqs
    tuple val(sample_id), path("*unmapped.fastq.gz"), emit: unmapped
    tuple val(sample_id), path("*.premap.log"), emit: log
    path("versions.yml"), emit: versions

    script:

    args = params.bowtie2_args

    
    """
    INDEX=\$(find -L ${smallrna_index}/ -name "*.rev.1.bt2" | sed 's/\\.rev\\.1\\.bt2\$//')
    if [ -z "\$INDEX" ]; then
        INDEX=\$(find -L ${smallrna_index}/ -name "*.rev.1.bt2l" | sed 's/\\.rev\\.1\\.bt2l\$//')
    fi
    if [ -z "\$INDEX" ]; then
        echo "No Bowtie2 index found in ${smallrna_index}" >&2
        exit 1
    fi

    bowtie2 $args \
        -U $reads \
        -p ${task.cpus} \
        -x \$INDEX \
        --un-gz ${sample_id}.unmapped.fastq.gz \
        -S ${sample_id}.sam \
        2> ${sample_id}.premap.log

    samtools sort -o ${sample_id}.bam -O bam -@ ${task.cpus} ${sample_id}.sam
    samtools index ${sample_id}.bam
    samtools view ${sample_id}.bam | cut -f3-5,10 | pigz > ${sample_id}.bam.seqs.gz
    rm ${sample_id}.sam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bowtie2: \$(bowtie2 --version | sed -n '1s/.* version //p')
        samtools: \$(samtools --version | sed -n '1s/samtools //p')
    END_VERSIONS

    """
}
