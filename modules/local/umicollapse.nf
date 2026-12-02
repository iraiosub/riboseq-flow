#!/usr/bin/env nextflow

nextflow.enable.dsl=2

// Restore the same output files and sample-ID tuples as UMITOOLS_DEDUPLICATE.
process UMICOLLAPSE_SORT {
    tag "${meta.id}"
    label 'process_medium'
    shell '/bin/bash', '-euo', 'pipefail'

    container 'docker.io/iraiosub/nf-riboseq-dedup@sha256:45a6f6e9a16a4b082e5cb9f2ebad554c60d64f744831cc762444bfd233c82f0a'

    publishDir "${params.outdir}/deduplicated", pattern: '*.dedup.sorted.bam*', mode: 'copy', overwrite: true
    publishDir "${params.outdir}/coverage_tracks", pattern: '*.dedup.bed.gz', mode: 'copy', overwrite: true
    publishDir "${params.outdir}/deduplicated", pattern: '*.dedup.log', mode: 'copy', overwrite: true

    input:
    tuple val(meta), path(bam), path(umicollapse_log)

    output:
    tuple val(meta.id), path('*.dedup.sorted.bam'), path('*.dedup.sorted.bam.bai'), emit: dedup_bam
    tuple val(meta.id), path('*.dedup.bed.gz'), emit: dedup_bed
    tuple val(meta.id), path('*.dedup.log'), emit: log
    path 'versions.yml', emit: versions

    script:
    def prefix = "${meta.id}.${meta.dedup_mode}.dedup"
    """
    samtools sort -@ ${task.cpus} $bam > ${prefix}.sorted.bam
    samtools index ${prefix}.sorted.bam
    bedtools bamtobed -i ${prefix}.sorted.bam | bedtools sort | gzip > ${prefix}.bed.gz

    # Retain the native log and add the counters expected by plot_sankey.R.
    cat $umicollapse_log > ${prefix}.log
    awk -F '\\t' '
        /^Number of input reads\\t/ { input = \$2; have_input = 1 }
        /^Number of reads after deduplicating\\t/ { output = \$2; have_output = 1 }
        END {
            if (!have_input || !have_output) {
                print "Missing UMICollapse read counts" > "/dev/stderr"
                exit 1
            }
            print "INFO Reads: Input Reads: " input
            print "INFO Number of reads out: " output
        }
    ' $umicollapse_log >> ${prefix}.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | sed -n '1s/samtools //p')
        bedtools: \$(bedtools --version | sed 's/^bedtools v//')
    END_VERSIONS
    """
}
