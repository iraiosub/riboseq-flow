#!/usr/bin/env nextflow

// Specify DSL2
nextflow.enable.dsl=2

process IDENTIFY_PSITES {

    tag "${sample_id}"
    label 'process_high'

    // conda "bioconda::ribowaltz=1.2.0"
    container "${ params.psite_implementation == 'python' ?
        'docker.io/iraiosub/nf-riboseq-qc@sha256:719e18799ff01b3071cb2187fcae78efaafe53faa604ca4a0bf224663f0cefba' :
        (workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/ribowaltz:1.2.0--r42hdfd78af_1' :
        'quay.io/biocontainers/ribowaltz:1.2.0--r42hdfd78af_1') }"

    publishDir "${params.outdir}/psites", saveAs: { filename ->
        if (filename == 'versions.yml' || filename.startsWith('psite_qc_inputs')) return null
        if (!params.psite_per_sample) return filename
        def file = new File(filename)
        def directory = filename.startsWith('offset_plot/') ? 'offset_plot/' : file.parent ? "${file.parent}/" : ''
        def name = file.name.startsWith("${sample_id}.") ? file.name : "${sample_id}.${file.name}"
        file.name.endsWith('.psite.tsv.gz') ? name : "${sample_id}/${directory}${name}"
    }, mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(bam_list)
    path(gtf)
    path(fasta)
    path(transcript_info)

    output:
    path("*psite_runtime.txt"), emit: runtime_info, optional: true
    path("*psite_filter_status.tsv"), emit: filter_status
    path("*psite_offset.tsv.gz"), emit: psite_offset, optional: true
    path("offset_plot/**/*.pdf"), emit: offset_plot, optional: true
    path("*.psite.tsv.gz"), emit: psites, optional: true
    path("*codon_coverage_rpf.tsv.gz"), emit: codon_coverage_rpf, optional: true
    path("*codon_coverage_psite.tsv.gz"), emit: codon_coverage_psite, optional: true
    path("*cds_coverage_psite.tsv.gz"), emit: cds_coverage, optional: true
    path("*nt_coverage_psite.tsv.gz"), emit: cds_window_coverage, optional: true
    path("*coverage*.tsv.gz"), emit: coverage_tables, optional: true
    path("ribowaltz_qc/*.pdf"), emit: ribowaltz_qc, optional: true
    tuple val(sample_id), path("psite_qc_inputs"), emit: qc_inputs, optional: true
    path("versions.yml"), emit: versions

    script:

    length_range = params.psite_length_range ?: params.expected_length
    periodicity_threshold = params.periodicity_threshold
    method = params.psite_method
    def genomic_coverage = params.genomic_psite_coverage || params.genomic_codon_coverage
    def sample_arg = params.psite_per_sample ? " '${sample_id.replace("'", "'\\''")}'" : ''
    def python_impl = params.psite_implementation == 'python'
    def launcher = python_impl ? 'python3' : 'Rscript --vanilla'
    def script_name = python_impl ? 'identify_psites.py' : 'identify_psites.R'
    def python_environment = python_impl ? """
        export PSITE_THREADS=${task.cpus}
        export PSITE_QC_DIR=psite_qc_inputs
        export PSITE_PROCESS='${task.process}'
        """ : ''
    def version_command = python_impl ? '' : "software_versions.R \"${task.process}\" riboWaltz data.table ggplot2 GenomicAlignments"

    // identify_p_sites.R -b $bam_folder -g $gtf -f $fasta -l $length_range --qc --method --periodicity

        """

        INPUT=`echo $bam_list | sed 's/ /,/g'`

        $python_environment

        $launcher "${workflow.projectDir}/bin/$script_name" \$INPUT $gtf $fasta $length_range $periodicity_threshold $method ${params.exclude_start} ${params.exclude_end} $transcript_info ${params.psite_per_sample} $genomic_coverage ${params.psite_transcripts}$sample_arg

        bash "${workflow.projectDir}/bin/prefix_psite_outputs.sh"$sample_arg

        $version_command

        """

}


process PLOT_PSITE_QC {

    tag "${sample_id}"
    label 'process_single'
    label 'process_medium_memory'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/ribowaltz:1.2.0--r42hdfd78af_1' :
        'quay.io/biocontainers/ribowaltz:1.2.0--r42hdfd78af_1' }"

    publishDir "${params.outdir}/psites", saveAs: { filename ->
        if (filename == 'versions.yml') return null
        if (!params.psite_per_sample) return filename
        def file = new File(filename)
        def directory = filename.startsWith('offset_plot/') ? 'offset_plot/' : file.parent ? "${file.parent}/" : ''
        def name = file.name.startsWith("${sample_id}.") ? file.name : "${sample_id}.${file.name}"
        "${sample_id}/${directory}${name}"
    }, mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(qc_inputs)

    output:
    path("offset_plot/**/*.pdf"), emit: offset_plot, optional: true
    path("ribowaltz_qc/*.pdf"), emit: ribowaltz_qc, optional: true
    path("versions.yml"), emit: versions

    script:
    def sample_arg = params.psite_per_sample ? " '${sample_id.replace("'", "'\\''")}'" : ''

        """
        export OMP_NUM_THREADS=1
        export OMP_THREAD_LIMIT=1
        export OPENBLAS_NUM_THREADS=1
        export MKL_NUM_THREADS=1
        export R_DATATABLE_NUM_THREADS=1

        Rscript --vanilla "${workflow.projectDir}/bin/plot_psite_qc.R" $qc_inputs
        bash "${workflow.projectDir}/bin/prefix_psite_outputs.sh"$sample_arg
        software_versions.R "${task.process}" riboWaltz data.table ggplot2 GenomicAlignments
        """
}


process MERGE_PSITE_TABLES {

    label 'process_medium'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/ribowaltz:1.2.0--r42hdfd78af_1' :
        'quay.io/biocontainers/ribowaltz:1.2.0--r42hdfd78af_1' }"

    publishDir "${params.outdir}/psites", pattern: "*.tsv.gz", mode: 'copy', overwrite: true

    input:
    path(tables, stageAs: 'tables/??/*')

    output:
    path("psite_offset.tsv.gz"), emit: psite_offset
    path("codon_coverage_rpf.tsv.gz"), emit: codon_coverage_rpf
    path("codon_coverage_psite.tsv.gz"), emit: codon_coverage_psite
    path("cds_coverage_psite.tsv.gz"), emit: cds_coverage
    path("*nt_coverage_psite.tsv.gz"), emit: cds_window_coverage
    path("versions.yml"), emit: versions

    script:

        """
        Rscript --vanilla ${workflow.projectDir}/bin/merge_psite_tables.R tables
        software_versions.R "${task.process}" data.table
        """

}



process PREPARE_PSITE_TRACKS {

    label 'process_single'

    container 'iraiosub/nf-riboseq@sha256:0c0c33861d533653fb8fe6091f247e302d68c1e9b55ee5f5faf46979a9750a4b'

    publishDir "${params.outdir}/annotation", pattern: "*.{rds,sizes}", mode: 'copy', overwrite: true

    input:
    path(gtf)
    path(fai)
    path(transcript_info)

    output:
    path("psite_exons.rds"), emit: annotation
    path("genome.chrom.sizes"), emit: sizes
    path("versions.yml"), emit: versions

    script:
        """
        Rscript ${workflow.projectDir}/bin/prepare_psite_tracks.R -g $gtf -f $fai -t $transcript_info

        software_versions.R "${task.process}" GenomicFeatures data.table optparse
        """
}

process GET_PSITE_TRACKS {

    tag "${meta.id}"
    label(params.psite_transcripts == 'all_cds' ? 'process_high' : 'process_low')

    container 'iraiosub/nf-riboseq@sha256:0c0c33861d533653fb8fe6091f247e302d68c1e9b55ee5f5faf46979a9750a4b'

    publishDir "${params.outdir}/coverage_tracks/psite", pattern: "*.psites.mapping_stats.tsv", mode: 'copy', overwrite: true

    input:
    tuple val(meta), path(psite_table)
    path(annotation)
    path(sizes)

    output:
    tuple val(meta), path("*.codon_coverage_psite.bed.gz"), emit: psite_bed
    tuple val(meta), path("*.psites.mapping_stats.tsv"), emit: mapping_stats
    tuple val(meta), path("*.forward.unsorted.bedgraph"), emit: forward, optional: true
    tuple val(meta), path("*.reverse.unsorted.bedgraph"), emit: reverse, optional: true
    path("versions.yml"), emit: versions

    script:
        """
        Rscript ${workflow.projectDir}/bin/get_psite_tracks.R -p $psite_table -a $annotation -s $sizes -o ${meta.id}

        software_versions.R "${task.process}" GenomicFeatures rtracklayer data.table optparse
        """
}

process SUMMARISE_PSITE_QC {

    label 'process_single'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/multiqc:1.19--pyhdfd78af_0' :
        'quay.io/biocontainers/multiqc:1.19--pyhdfd78af_0' }"

    publishDir "${params.outdir}/riboseq_qc/multiqc_tables", pattern: "psite_*_mqc.json", mode: 'copy', overwrite: true

    input:
    path(psites)
    path(filter_status, stageAs: 'filter_status/??/*')

    output:
    path("psite_*_mqc.json"), emit: mqc, optional: true
    path("versions.yml"), emit: versions

    script:
        """
        psite_multiqc.py --transcripts ${params.psite_transcripts} --implementation ${params.psite_implementation} --filter-status-dir filter_status $psites
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python --version 2>&1 | sed 's/Python //')
        END_VERSIONS
        """
}


process RUST_QC {

label 'process_medium'

    container 'iraiosub/nf-riboseq-qc@sha256:719e18799ff01b3071cb2187fcae78efaafe53faa604ca4a0bf224663f0cefba'

    publishDir "${params.outdir}/riboseq_qc/rust_analysis/", pattern: "*.rust_{analysis,lengths}.{pdf,tsv}", mode: 'copy', overwrite: true
    
    input:
    path(transcript_fasta)
    path(transcript_info)
    path (psites)


    output:
    path("*.rust_analysis.pdf"), emit: rust_analysis
    path("*.rust_analysis.tsv"), emit: rust_table
    path("*.rust_lengths.tsv"), emit: lengths
    path("versions.yml"), emit: versions

    script:

        """
        make_rust_ratio_plots.R -f $transcript_fasta -t $transcript_info -p $psites

        software_versions.R "${task.process}" tidyverse Biostrings optparse dplyr
            
        """

}


process SUMMARISE_RUST_QC {

    label 'process_single'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/multiqc:1.19--pyhdfd78af_0' :
        'quay.io/biocontainers/multiqc:1.19--pyhdfd78af_0' }"

    publishDir "${params.outdir}/riboseq_qc/multiqc_tables", pattern: "rust_*_mqc.json", mode: 'copy', overwrite: true

    input:
    path(profiles)
    path(lengths)
    path(qc_summary)

    output:
    path("rust_*_mqc.json"), emit: mqc
    path("versions.yml"), emit: versions

    script:
        """
        rust_multiqc.py --qc-summary $qc_summary --profiles $profiles --lengths $lengths
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python --version 2>&1 | sed 's/Python //')
        END_VERSIONS
        """
}
