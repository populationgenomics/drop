/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CPG: --force, rerun named stages of a resumed run
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    On a resumed run (-resume, or Resume in Seqera), --force 'stage, stage' reruns those stages instead of taking
    them from the cache. Everything downstream of a forced stage reruns too, as its inputs are new; everything
    upstream stays cached. Without resume, every task runs anyway, so --force changes nothing.

    Self-contained, to copy into another pipeline. Two parts:

    1. Config: one selector per stage, turning its cache off when the stage is named. Nextflow config can't
       define or import functions, so it's this expression each time (see conf/cpg.config):

           params.force = ''
           process {
               withName: 'EXPORT_SEQR' {
                   cache = !('export' in (params.force ?: '').tokenize(', '))
               }
           }

    2. Script: validateForce() with the same stage names, at the start of the workflow, so a typo fails the run
       instead of silently forcing nothing:

           include { validateForce } from './subworkflows/cpg/force'
           workflow {
               validateForce(['counts', 'export'])
               ...
           }
----------------------------------------------------------------------------------------
*/

// The stages named in --force, each one of `stages` (the pipeline's selectors in config). Fails on an unknown
// name; warns when the run isn't resumed, as --force then has no effect
def validateForce(List stages) {
    def forced = (params.force ?: '').toString().tokenize(', ').unique()
    def unknown = forced.findAll { stage -> !(stage in stages) }
    if (unknown) {
        error("--force: unknown stage(s) ${unknown.join(', ')}. Stages: ${stages.join(', ')}")
    }
    if (forced && !workflow.resume) {
        log.warn("--force ${forced.join(', ')} only applies to a resumed run; this run isn't resumed, so every task runs anyway")
    }
    if (forced && workflow.resume) {
        log.info("--force: rerunning ${forced.join(', ')}, and everything downstream of them")
    }
    return forced
}
