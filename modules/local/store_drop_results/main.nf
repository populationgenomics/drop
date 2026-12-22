// CPG: a cohort's DROP results -> each dataset's bucket, registered in its Metamist project; see bin/store_drop_results.py
process STORE_DROP_RESULTS {
    tag "${meta.id}"
    label 'process_single'

    container "${params.cpg_container}"

    input:
    tuple val(meta), path(outrider), path(fraser), path(tpm), path(seqr_export, stageAs: 'seqr_export')
    path sg_map
    val cohort
    val attempt     // [run_id, attempt, forced, replaces] (subworkflows/cpg/runs)

    output:
    path 'store/**', emit: files

    script:
    """
    store_drop_results.py \\
        --sg-map ${sg_map} \\
        --cohort ${cohort} \\
        --ar-guid ${params.arGuid} \\
        --run-id ${attempt.run_id} \\
        --attempt ${attempt.attempt} \\
        --forced '${attempt.forced}' \\
        --replaces '${attempt.replaces}' \\
        --cpg-version ${params.cpg_version} \\
        --access-level ${params.accessLevel} \\
        --annotation ${meta.annotation} \\
        --drop-group ${meta.drop_group} \\
        --fraser-version ${params.as_fraser_version} \\
        --outrider ${outrider} \\
        --fraser ${fraser} \\
        --tpm ${tpm} \\
        --seqr-export ${seqr_export}
    """

    stub:
    """
    mkdir -p store
    touch store/stub
    """
}
