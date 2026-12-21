#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CPG: nf-core/drop on a Metamist cohort, then its results to seqr and Metamist
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    The CPG entry point, launched by analysis-runner (which loads conf/cpg.config). It runs the core pipeline
    exactly as main.nf does, then:
    - EXPORT_SEQR: the seqr upload files, published to seqr's loading bucket
    - STORE_DROP_RESULTS: each dataset's share in its own bucket, registered in its Metamist project
    so the CPG steps stay out of upstream's workflows. prepare.nf builds the sample sheet (--input) and
    sg_map.tsv (--sg_map) first.

    The setup up to DROP() mirrors main.nf's workflow: keep it in step when upstream changes main.nf
    (tests/python/test_cpg_main_mirrors_main.py checks). The one difference: ae_groups and as_groups name the
    cohort's DROP group, as DROP's aberrant expression drops every sample when ae_groups is empty. DROP is
    called directly, not through a wrapper workflow, so the process names (DROP:...) match the withName
    selectors in conf/modules.config and conf/cpg.config.

    analysis-runner seqera --dataset seqr --access-level standard --main-script cpg_main.nf \
        --params-file params.yaml ...
----------------------------------------------------------------------------------------
*/

include { DROP                              } from './workflows/drop'
include { GATK4_CREATESEQUENCEDICTIONARY as GATK4_CREATESEQUENCEDICTIONARY_UCSC } from './modules/nf-core/gatk4/createsequencedictionary/main'
include { GATK4_CREATESEQUENCEDICTIONARY as GATK4_CREATESEQUENCEDICTIONARY_NCBI } from './modules/nf-core/gatk4/createsequencedictionary/main'
include { PIPELINE_INITIALISATION           } from './subworkflows/local/utils_nfcore_drop_pipeline'
include { PIPELINE_COMPLETION               } from './subworkflows/local/utils_nfcore_drop_pipeline'
include { EXPORT_SEQR                       } from './modules/local/export_seqr/main'
include { STORE_DROP_RESULTS                } from './modules/local/store_drop_results/main'
include { validateCpgParams                 } from './subworkflows/cpg/utils'
include { checkCpgRun                       } from './subworkflows/cpg/utils'
include { cpgDropGroups                     } from './subworkflows/cpg/utils'
include { validateForce                     } from './subworkflows/cpg/force'
include { startCpgRun                       } from './subworkflows/cpg/runs'
include { finishCpgRun                      } from './subworkflows/cpg/runs'

workflow {

    main:

    // CPG params and run rules, before anything starts
    validateCpgParams()
    checkCpgRun()
    // --force: the stages conf/cpg.config can rerun on a resumed run
    def forced = validateForce(['prep', 'counts', 'outrider', 'fraser', 'export', 'store'])
    // this run's attempt (subworkflows/cpg/runs): the identity params and --force are checked against the last
    def run = startCpgRun(forced)
    // what the CPG steps get of it: stable across a plain resume, so their cache still applies
    def attempt = [ run_id: run.run_id, attempt: run.attempt, forced: run.forced.join(','), replaces: run.replaces ]

    //
    // As main.nf
    //

    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        args,
        params.outdir,
        params.input,
        params.help,
        params.help_full,
        params.show_hidden
    )

    if(!params.ucsc_fasta && !params.ncbi_fasta) {
        error "You must provide either a UCSC FASTA file (--ucsc_fasta) or a NCBI FASTA file (--ncbi_fasta)."
    }

    def ucsc_fasta = params.ucsc_fasta ? channel.value([[id: 'ucsc'], file(params.ucsc_fasta)]) : channel.of([[id:'ucsc'], []])
    def ucsc_fai = params.ucsc_fai ? channel.value([[id: 'ucsc'], file(params.ucsc_fai)]) : channel.of([[id:'ucsc'], []])
    def ncbi_fasta = params.ncbi_fasta ? channel.value([[id: 'ncbi'], file(params.ncbi_fasta)]) : channel.of([[id:'ncbi'], []])
    def ncbi_fai = params.ncbi_fai ? channel.value([[id: 'ncbi'], file(params.ncbi_fai)]) : channel.of([[id:'ncbi'], []])

    def qc_vcf = params.mae_qc_vcf ?
        channel.value([[id: 'qc_vcf'], file(params.mae_qc_vcf), params.mae_qc_vcf_tbi ? file(params.mae_qc_vcf_tbi) : []]) :
        [[:], [], []]

    def ucsc_dict = channel.of([[id:'ucsc'], []])
    if (params.ucsc_dict) {
        ucsc_dict = channel.value([[id: 'ucsc'], file(params.ucsc_dict)])
    } else if (params.ucsc_fasta) {
        GATK4_CREATESEQUENCEDICTIONARY_UCSC(
            ucsc_fasta
        )
        ucsc_dict = GATK4_CREATESEQUENCEDICTIONARY_UCSC.out.dict.collect()
    }

    def ncbi_dict = channel.of([[id:'ncbi'], []])
    if (params.ncbi_dict) {
        ncbi_dict = channel.value([[id: 'ncbi'], file(params.ncbi_dict)])
    } else if (params.ncbi_fasta) {
        GATK4_CREATESEQUENCEDICTIONARY_NCBI(
            ncbi_fasta
        )
        ncbi_dict = GATK4_CREATESEQUENCEDICTIONARY_NCBI.out.dict.collect()
    }

    def samplesheet_file = channel.value([[id: 'samplesheet'], file(params.input)])
    def hpo_file = params.hpo_file ? channel.value([[id: 'hpo'], file(params.hpo_file)]) : [[:], []]

    def ae_groups = cpgDropGroups() // CPG: the cohort's one group, named (DROP's empty "every group" misses it)
    def ae_genes_to_test = params.ae_genes_to_test ? channel.value([[id: 'genes_to_test'], file(params.ae_genes_to_test)]) : [[:], []]

    def as_groups = cpgDropGroups() // CPG: the cohort's one group, named (DROP's empty "every group" misses it)
    def as_genes_to_test = params.as_genes_to_test ? channel.value([[id: 'genes_to_test'], file(params.as_genes_to_test)]) : [[:], []]

    def mae_groups = params.mae_groups ? params.mae_groups.tokenize(",") : []
    def mae_qc_groups = params.mae_qc_groups ? params.mae_qc_groups.tokenize(",") : []

    DROP (
        PIPELINE_INITIALISATION.out.samplesheet,
        samplesheet_file,
        ucsc_fasta,
        ucsc_fai,
        ncbi_fasta,
        ncbi_fai,
        ucsc_dict,
        ncbi_dict,
        PIPELINE_INITIALISATION.out.gene_annotation,
        hpo_file,
        qc_vcf,
        params.ae_skip,
        ae_groups,
        ae_genes_to_test,
        params.as_skip,
        as_groups,
        params.as_fraser_version,
        as_genes_to_test,
        params.mae_skip,
        mae_groups,
        mae_qc_groups
    )

    //
    // CPG: results to seqr and Metamist
    //

    // keyed on [annotation, DROP group]. OUTRIDER and FRASER always both run (checkCpgRun), so every key has all
    // three tables
    def ch_results = DROP.out.outrider_results
        .map { meta, tsv -> [ [meta.id, meta.drop_group], tsv ] }
        .join(
            DROP.out.tpm.map { meta, tsv -> [ [meta.id, meta.drop_group], tsv ] },
            failOnMismatch: true, failOnDuplicate: true
        )
        .join(
            DROP.out.fraser_junctions.map { meta, tsv -> [ [meta.annotation, meta.drop_group], tsv ] },
            failOnMismatch: true, failOnDuplicate: true
        )
        .map { key, outrider, tpm, fraser ->
            [ [ id: "${key[1]}.${key[0]}", annotation: key[0], drop_group: key[1] ], outrider, fraser, tpm ]
        }

    def ch_export_input = ch_results
        .map { meta, outrider, fraser, tpm -> [ [id: meta.annotation], meta, outrider, fraser, tpm ] }
        .combine(DROP.out.gene_name_mapping, by: 0)
        .map { _annotation, meta, outrider, fraser, tpm, gene_name_mapping ->
            [ meta, outrider, fraser, tpm, gene_name_mapping ]
        }

    def sg_map = file(params.sg_map, checkIfExists: true)

    // seqr upload files, published to seqr's loading bucket (conf/cpg.config)
    EXPORT_SEQR(
        ch_export_input,
        sg_map,
        params.seqr_gene_ids ? file(params.seqr_gene_ids, checkIfExists: true) : [],
        params.cohort,
        attempt.run_id
    )

    // each dataset's share, in its own bucket, registered in its Metamist project
    STORE_DROP_RESULTS(
        ch_results.join(EXPORT_SEQR.out.dir, failOnMismatch: true, failOnDuplicate: true),
        sg_map,
        params.cohort,
        attempt
    )

    //
    // As main.nf
    //

    PIPELINE_COMPLETION (
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        params.hook_url,
        DROP.out.multiqc_report
    )

    onComplete:
    // complete only when the whole run succeeded: --force builds on complete attempts
    finishCpgRun(run, workflow.success)
}
