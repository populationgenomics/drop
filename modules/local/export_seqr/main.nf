// CPG: DROP results for one (annotation, DROP group) -> seqr RNA-seq upload files; see bin/export_seqr_rna.py
process EXPORT_SEQR {
    tag "${meta.id}"
    label 'process_single'

    container "${params.cpg_container}"

    input:
    tuple val(meta), path(outrider), path(fraser), path(tpm), path(gene_name_mapping)
    path sg_map
    path seqr_gene_ids
    val cohort
    val ar_guid     // the analysis-runner GUID: names the folder and the files

    output:
    // the upload files, under <ar_guid>/<dataset>/<tissue>-<product>/; published as one folder (conf/cpg.config)
    tuple val(meta), path("${ar_guid}")   , emit: dir
    path 'export_*.tsv'                   , emit: reports

    script:
    def inputs = [
        seqr_gene_ids ? "--seqr-gene-ids ${seqr_gene_ids}" : '',
        params.seqr_project_override ? "--seqr-project-override ${params.seqr_project_override}" : '',
        params.ignore_exome_check ? '--ignore-exome-check' : '',
    ].findAll { arg -> arg }.join(' ')
    """
    export_seqr_rna.py \\
        --sg-map ${sg_map} \\
        --cohort ${cohort} \\
        --ar-guid ${ar_guid} \\
        --outrider ${outrider} \\
        --fraser ${fraser} \\
        --tpm ${tpm} \\
        --gene-name-mapping ${gene_name_mapping} \\
        ${inputs} \\
        --output-dir ${ar_guid}

    # one report per (annotation, DROP group), so several tasks can publish into the same folder; kept out of
    # seqr_export/, which is the upload
    mv ${ar_guid}/export_report.tsv export_report.${ar_guid}.${meta.id}.tsv
    mv ${ar_guid}/export_skipped.tsv export_skipped.${ar_guid}.${meta.id}.tsv
    """

    stub:
    """
    mkdir -p ${ar_guid}
    printf 'data_type\\tseqr_project_guid\\tseqr_tissue\\tseqr_product\\tfile\\trows\\tsamples\\n' > export_report.${ar_guid}.${meta.id}.tsv
    printf 'sg_id\\treason\\n' > export_skipped.${ar_guid}.${meta.id}.tsv
    """
}