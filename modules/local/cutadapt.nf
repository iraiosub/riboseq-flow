#!/usr/bin/env nextflow

// Specify DSL2
nextflow.enable.dsl=2

process CUTADAPT {
    tag "${sample_id}"
    label 'process_high'
    label 'process_low_memory'

    // conda 'bioconda::cutadapt=4.2'
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/cutadapt:4.2--py39hbf8eff0_0' :
        'quay.io/biocontainers/cutadapt:4.2--py39hbf8eff0_0' }"

    publishDir "${params.outdir}/preprocessed", pattern: "*.log", mode: 'copy', overwrite: true
    if (params.save_trimmed) publishDir "${params.outdir}/preprocessed", pattern: "*.fastq.gz", mode: 'copy', overwrite: true


    input:
        tuple val(sample_id), path(reads)

    output:
        tuple val(sample_id), path("${sample_id}.trimmed.fastq.gz"), emit: trimmed_fastq // necessary for Ribocutter
        tuple val(sample_id), path("${sample_id}.cut.fastq.gz"), emit: cut_fastq // necessary for length analyses
        tuple val(sample_id), path("${sample_id}.filtered.fastq.gz"), emit: filtered_fastq // used as input for pre-mapping
        tuple val(sample_id), path("*.log"), emit: log
        path("versions.yml"), emit: versions

    script:

    def umi_5p = params.containsKey('cutadapt_umi_5p') ? params['cutadapt_umi_5p'] : 0
    def umi_3p = params.containsKey('cutadapt_umi_3p') ? params['cutadapt_umi_3p'] : 0
    umi_5p = new BigDecimal(umi_5p.toString()).intValueExact()
    umi_3p = new BigDecimal(umi_3p.toString()).intValueExact()
    def cutadapt_umi = umi_5p > 0 || umi_3p > 0

    // Define core args for trimming
    trim_args = " -j ${task.cpus} -q ${params.minimum_quality} -o ${sample_id}.trimmed.fastq.gz"

    // Append adapter-specific args
    adapter_args = ""
    if (params.adapter_threeprime) adapter_args += " -a '${params.adapter_threeprime.replace("'", "'\\''")}'"
    if (params.adapter_fiveprime) adapter_args += " -g '${params.adapter_fiveprime.replace("'", "'\\''")}'"
    if (!cutadapt_umi && params.adapter_threeprime && params.adapter_fiveprime && params.times_trimmed < 2) params.times_trimmed = 2
    def trim_times = cutadapt_umi && params.adapter_threeprime && params.adapter_fiveprime && params.times_trimmed < 2 ? 2 : params.times_trimmed
    adapter_args += " -n ${trim_times}"
    if (params.discard_untrimmed) adapter_args += " --discard-untrimmed"

    // Define args for cutting bases from the end of the reads
    cut_args = " -j ${task.cpus} -u ${params.cut_end} -o ${sample_id}.cut.fastq.gz"

    // Define args for filtering reads based on length
    filter_args = " -j ${task.cpus} --minimum-length ${params.minimum_length} -o ${sample_id}.filtered.fastq.gz"

    def umi_length = (long) umi_5p + umi_3p
    def adapter_trim_args
    def umi_args
    def rename
    if (cutadapt_umi) {
        // Adapter removal precedes UMI extraction. Quality trimming follows the
        // UMI cuts so a low-quality barcode cannot shift the extraction boundary.
        // Reject incomplete UMIs before cutting; -u alone accepts shorter reads.
        adapter_trim_args = " -j ${task.cpus} --minimum-length ${umi_length} -o ${sample_id}.adapter_trimmed.fastq.gz"
        umi_args = " -j ${task.cpus}"
        if (umi_5p > 0) umi_args += " -u ${umi_5p}"
        if (umi_3p > 0) umi_args += " -u -${umi_3p}"
        rename = "{id}${params['umi_separator']}{cut_prefix}{cut_suffix} {comment}"
        umi_args += " --rename='${rename.replace("'", "'\\''")}' -q ${params.minimum_quality} -o ${sample_id}.trimmed.fastq.gz"

        // Keep the same public FASTQ stages: UMIs are gone in trimmed_fastq
        // (Ribocutter input), cut_end is applied next, then length filtering.
        // --rename adds a space before an empty comment; strip it in the next
        // pass to avoid trailing whitespace in the final headers.
        return """
        cutadapt ${adapter_trim_args}${adapter_args} $reads > ${sample_id}.cutadapt_trim.log
        cutadapt ${umi_args} ${sample_id}.adapter_trimmed.fastq.gz > ${sample_id}.cutadapt_umi.log
        cutadapt ${cut_args} --strip-suffix ' ' ${sample_id}.trimmed.fastq.gz > ${sample_id}.cutadapt_cut.log
        cutadapt ${filter_args} ${sample_id}.cut.fastq.gz > ${sample_id}.cutadapt_filter.log

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python --version 2>&1 | sed 's/Python //')
            cutadapt: \$(cutadapt --version)
        END_VERSIONS
        """
    }

    """
    cutadapt ${trim_args}${adapter_args} $reads > ${sample_id}.cutadapt_trim.log
    cutadapt ${cut_args} ${sample_id}.trimmed.fastq.gz > ${sample_id}.cutadapt_cut.log
    cutadapt ${filter_args} ${sample_id}.cut.fastq.gz > ${sample_id}.cutadapt_filter.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //')
        cutadapt: \$(cutadapt --version)
    END_VERSIONS
    """

}




// The two processes below are CUTADAPT split in two, for --cutadapt_first:
// CUTADAPT_TRIM -> UMITOOLS_EXTRACT -> CUTADAPT_CUT_FILTER.
// Quality trimming follows UMI extraction so barcode bases cannot be removed
// before they are recorded. cut_end and length filtering still run last.

process CUTADAPT_TRIM {
    tag "${sample_id}"
    label 'process_high'
    label 'process_low_memory'

    // conda 'bioconda::cutadapt=4.2'
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/cutadapt:4.2--py39hbf8eff0_0' :
        'quay.io/biocontainers/cutadapt:4.2--py39hbf8eff0_0' }"

    publishDir "${params.outdir}/preprocessed", pattern: "*.log", mode: 'copy', overwrite: true
    if (params.save_trimmed) publishDir "${params.outdir}/preprocessed", pattern: "*.fastq.gz", mode: 'copy', overwrite: true


    input:
        tuple val(sample_id), path(reads)

    output:
        // UMIs are still part of the read sequence here, hence not named *.trimmed.fastq.gz
        tuple val(sample_id), path("${sample_id}.adapter_trimmed.fastq.gz"), emit: trimmed_fastq // input for UMI extraction
        tuple val(sample_id), path("*.log"), emit: log
        path("versions.yml"), emit: versions

    script:

    // Define core args for trimming
    trim_args = " -j ${task.cpus} -o ${sample_id}.adapter_trimmed.fastq.gz"

    // UMI-tools stops with an error on a read shorter than a string pattern (with a regex, such reads
    // just do not match), so reads left too short to hold the UMI are discarded here
    if (params.umi_extract_method == 'string' && params.umi_pattern) trim_args += " --minimum-length ${params.umi_pattern.length()}"

    // Append adapter-specific args
    times_trimmed = params.adapter_threeprime && params.adapter_fiveprime && params.times_trimmed < 2 ? 2 : params.times_trimmed
    adapter_args = ""
    if (params.adapter_threeprime) adapter_args += " -a '${params.adapter_threeprime.replace("'", "'\\''")}'"
    if (params.adapter_fiveprime) adapter_args += " -g '${params.adapter_fiveprime.replace("'", "'\\''")}'"
    adapter_args += " -n ${times_trimmed}"
    if (params.discard_untrimmed) adapter_args += " --discard-untrimmed"

    """
    cutadapt ${trim_args}${adapter_args} $reads > ${sample_id}.cutadapt_trim.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //')
        cutadapt: \$(cutadapt --version)
    END_VERSIONS
    """

}


process CUTADAPT_CUT_FILTER {
    tag "${sample_id}"
    label 'process_high'
    label 'process_low_memory'

    // conda 'bioconda::cutadapt=4.2'
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/cutadapt:4.2--py39hbf8eff0_0' :
        'quay.io/biocontainers/cutadapt:4.2--py39hbf8eff0_0' }"

    publishDir "${params.outdir}/preprocessed", pattern: "*.log", mode: 'copy', overwrite: true
    if (params.save_trimmed) publishDir "${params.outdir}/preprocessed", pattern: "*.fastq.gz", mode: 'copy', overwrite: true


    input:
        tuple val(sample_id), path(reads) // adapter-trimmed reads with UMIs moved to the header

    output:
        tuple val(sample_id), path("${sample_id}.cut.fastq.gz"), emit: cut_fastq // necessary for length analyses
        tuple val(sample_id), path("${sample_id}.filtered.fastq.gz"), emit: filtered_fastq // used as input for pre-mapping
        tuple val(sample_id), path("*.log"), emit: log
        path("versions.yml"), emit: versions
        tuple val(sample_id), path("${sample_id}.trimmed.fastq.gz"), emit: trimmed_fastq // UMI-free, quality-trimmed input for Ribocutter

    script:

    // Keep quality trimming separate from -u: Cutadapt applies -u before -q
    // within one invocation, but cut_end must follow quality trimming.
    quality_args = " -j ${task.cpus} -q ${params.minimum_quality} -o ${sample_id}.trimmed.fastq.gz"

    // Define args for cutting bases from the end of the reads
    cut_args = " -j ${task.cpus} -u ${params.cut_end} -o ${sample_id}.cut.fastq.gz"

    // Define args for filtering reads based on length
    filter_args = " -j ${task.cpus} --minimum-length ${params.minimum_length} -o ${sample_id}.filtered.fastq.gz"

    """
    cutadapt ${quality_args} $reads > ${sample_id}.cutadapt_quality.log
    cutadapt ${cut_args} ${sample_id}.trimmed.fastq.gz > ${sample_id}.cutadapt_cut.log
    cutadapt ${filter_args} ${sample_id}.cut.fastq.gz > ${sample_id}.cutadapt_filter.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //')
        cutadapt: \$(cutadapt --version)
    END_VERSIONS
    """

}
