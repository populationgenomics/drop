#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CPG: build the DROP sample sheet for a Metamist RNA cohort
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Run before main.nf, whose --input is the samplesheet.tsv written here, and whose --sg_map is
    the sg_map.tsv. A separate entry point because DROP parses --input during initialisation.
    See docs/CPG_METAMIST_SEQR_DESIGN.md (T2.3).

    nextflow run prepare.nf --cohort COH0001 --outdir gs://.../drop/COH0001/prepare
----------------------------------------------------------------------------------------
*/

include { BUILD_DROP_SAMPLESHEET } from './modules/local/build_drop_samplesheet'
include { validateCpgParams      } from './subworkflows/cpg/utils'

workflow {
    main:
    // the CPG params, from conf/cpg.config (loaded for analysis-runner launches), against assets/schema_cpg.json
    validateCpgParams()
    if (!params.cohort) {
        error "--cohort is required: the Metamist cohort ID to build the sample sheet for"
    }
    if (!params.outdir) {
        error "--outdir is required: where samplesheet.tsv and sg_map.tsv are published"
    }

    BUILD_DROP_SAMPLESHEET(params.cohort, params.seqr_data_type, params.allow_repeats)
}