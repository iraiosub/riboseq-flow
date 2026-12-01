#!/usr/bin/env nextflow

// Specify DSL2
nextflow.enable.dsl=2

process RIBOSEQ_QC {
    
    tag "${sample_id}"
    label 'process_medium'

    container 'iraiosub/nf-riboseq-qc@sha256:719e18799ff01b3071cb2187fcae78efaafe53faa604ca4a0bf224663f0cefba'

    publishDir "${params.outdir}/riboseq_qc", pattern: "*.qc_results.*", mode: 'copy', overwrite: true
    publishDir "${params.outdir}/riboseq_qc/qc_tables", pattern: "*_qc.tsv.gz", mode: 'copy', overwrite: true

    input:
        tuple val(sample_id), path(bam), path(bai), path(before_dedup_length_analysis), path(after_premap_length_analysis), path(after_dedup_length_analysis)
        path(transcript_info)
    
    output:
        tuple val(sample_id), path("*.qc_results.tsv.gz"), emit: qc
        path("*.qc_results.pdf"), emit: plots
        tuple val(sample_id), path("*_qc.tsv.gz"), emit: qc_tables
        tuple val(sample_id), path("*_fq_length_mqc.tsv"), emit: fq_length_distr
        tuple val(sample_id), path("*_useful_length_mqc.tsv"), emit: useful_length_distr
        tuple val(sample_id), path("*_region_counts_mqc.tsv"), emit: region_counts
        tuple val(sample_id), path("*_start_dist_mqc.tsv"), emit: start_dist
        tuple val(sample_id), path("*_frame_mqc.tsv"), emit: frame_counts
        path("versions.yml"), emit: versions
        

    script:
        
        expected_length_range = params.expected_length
        def version_command = """software_versions.R "${task.process}" tidyverse Rsamtools patchwork data.table optparse dplyr"""

        if (params.with_umi && !params.skip_premap) 

            """
            RIBOSEQ_QC_THREADS=${task.cpus} riboseq_qc.R -b $bam -t $transcript_info -o ${sample_id} --after_premap $after_premap_length_analysis --before_dedup $before_dedup_length_analysis --after_dedup $after_dedup_length_analysis --expected_length $expected_length_range
            $version_command
            """
        
        else if (!params.with_umi && !params.skip_premap) 

            """
            RIBOSEQ_QC_THREADS=${task.cpus} riboseq_qc.R -b $bam -t $transcript_info -o ${sample_id} --after_premap $after_premap_length_analysis --before_dedup $before_dedup_length_analysis --expected_length $expected_length_range
            $version_command
            """

        else if (params.with_umi && params.skip_premap) 
            
            """
            RIBOSEQ_QC_THREADS=${task.cpus} riboseq_qc.R -b $bam -t $transcript_info -o ${sample_id} --before_dedup $before_dedup_length_analysis --after_dedup $after_dedup_length_analysis --expected_length $expected_length_range
            $version_command
            """

        else 
            """
            RIBOSEQ_QC_THREADS=${task.cpus} riboseq_qc.R -b $bam -t $transcript_info -o ${sample_id} --before_dedup $before_dedup_length_analysis --expected_length $expected_length_range
            $version_command
            """

}       


process SUMMARISE_RIBOSEQ_QC {
    
    tag "${workflow.runName}"
    label 'process_single'

    container 'iraiosub/nf-riboseq-qc@sha256:719e18799ff01b3071cb2187fcae78efaafe53faa604ca4a0bf224663f0cefba'

    publishDir "${params.outdir}/riboseq_qc", pattern: "*.pdf", mode: 'copy', overwrite: true
    publishDir "${params.outdir}/riboseq_qc", pattern: "qc_summary.tsv.gz", mode: 'copy', overwrite: true
    publishDir "${params.outdir}/riboseq_qc/multiqc_tables", pattern: "*_mqc.tsv", mode: 'copy', overwrite: true

    input:
        path(qc_tables)
        path(fq_length_tables)
        path(useful_length_tables)
        path(region_counts_tables)
        path(start_dist_tables)
        path(end_dist_tables)
        path(mapping_counts_tables)
        path(frame_counts_tables)
        path(length_filter_tables)
    
    output:
        path("qc_summary.pdf"), emit: plot
        path("qc_summary.tsv.gz"), emit: qc
        path("*_mqc.tsv"), emit: mqc
        path("versions.yml"), emit: versions


    script:

        """
        INPUT_QC=`echo $qc_tables | sed 's/ /,/g'`
        INPUT_FQ_LEN=`echo $fq_length_tables | sed 's/ /,/g'`
        INPUT_USEFUL_LEN=`echo $useful_length_tables | sed 's/ /,/g'`
        INPUT_REGION=`echo $region_counts_tables | sed 's/ /,/g'`
        INPUT_START_DIST=`echo $start_dist_tables | sed 's/ /,/g'`
        INPUT_END_DIST=`echo $end_dist_tables | sed 's/ /,/g'`
        INPUT_MAPPING_COUNTS=`echo $mapping_counts_tables | sed 's/ /,/g'`
        INPUT_FRAME=`echo $frame_counts_tables | sed 's/ /,/g'`
        INPUT_LENGTH_FILTER=`echo $length_filter_tables | sed 's/ /,/g'`
        
        riboseq_qc_summary.R -i \$INPUT_QC -l \$INPUT_FQ_LEN -u \$INPUT_USEFUL_LEN -r \$INPUT_REGION --start_dist_list \$INPUT_START_DIST --end_dist_list \$INPUT_END_DIST -m \$INPUT_MAPPING_COUNTS -f \$INPUT_FRAME --length_filter_list \$INPUT_LENGTH_FILTER
        rm $fq_length_tables $useful_length_tables $region_counts_tables $start_dist_tables $end_dist_tables $mapping_counts_tables $frame_counts_tables $length_filter_tables
        software_versions.R "${task.process}" tidyverse patchwork data.table optparse dplyr htmltools
        
        """

}


process TRACK_READS {
    
    tag "${sample_id}"
    label 'process_single'

    container 'iraiosub/nf-riboseq-qc@sha256:719e18799ff01b3071cb2187fcae78efaafe53faa604ca4a0bf224663f0cefba'

    publishDir "${params.outdir}/riboseq_qc/read_fate", saveAs: { filename -> filename == 'versions.yml' ? null : filename }, mode: 'copy', overwrite: true

    input:
        tuple val(sample_id), path(preprocess_log), path(premap_log), path(map_log), path(dedup_log), path(qc_log)
    
    output:
        tuple val(sample_id), path("*_sankey.html"), path("*_sankey_files"), emit: sankey
        tuple val(sample_id), path("*_mapping_counts_mqc.tsv"), emit: mapping_counts
        tuple val(sample_id), path("*_length_filter_mqc.tsv"), emit: length_filter
        path("versions.yml"), emit: versions


    script:

        """
        plot_sankey.R -d .
        software_versions.R "${task.process}" networkD3 optparse tidyverse data.table
        """


}

process PCA {
 
    label 'process_single'

    container 'iraiosub/nf-riboseq@sha256:0c0c33861d533653fb8fe6091f247e302d68c1e9b55ee5f5faf46979a9750a4b'

    publishDir "${params.outdir}/riboseq_qc/pca", pattern: '*.{gz,pdf}', mode: 'copy', overwrite: true
    publishDir "${params.outdir}/riboseq_qc/multiqc_tables", pattern: "*_mqc.tsv", mode: 'copy', overwrite: true

    input:
    path(featurecounts_table)
    path(cds_table)
    path(cds_window_table)
    path(transcript_info)

    output:
    path("pca.pdf"), emit: pca_plot, optional: true
    path("*rlog.tsv.gz"), emit: rlog, optional: true
    path("*pca_mqc.tsv"), emit: pca_mqc, optional: true
    path("versions.yml"), emit: versions

    script:

        """
        plot_pca.R --featurecounts $featurecounts_table --cds $cds_table --cds_window $cds_window_table --transcript_info $transcript_info
        software_versions.R "${task.process}" DESeq2 optparse tidyverse data.table cowplot dplyr
            
        """

}

