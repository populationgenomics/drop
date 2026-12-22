/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CPG: attempts of a cohort's run, and the checks that keep forced reruns safe
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Every cpg_main.nf run into an --outdir is an attempt, recorded in <outdir>/pipeline_info/cpg_runs.json:
    attempt number, analysis-runner GUID, forced stages, start, the params that define the results (IDENTITY),
    and status (running, complete, failed).

    - A fresh launch, or a resume with --force, starts the next attempt; a plain resume continues the last one,
      so its cache still applies.
    - Outputs are named <arGuid>_attempt<N> (cpgRunId), so an attempt never overwrites an earlier one, and the
      store step deactivates the attempt it replaces once the new one is registered.
    - Any IDENTITY param differing from the record fails the run: those results would mean something else, so
      they need a new --outdir and a fresh launch. That includes cpg_container: other code, a fresh run.
    - Each attempt records cpg_version (conf/cpg.config, bumped with bump-my-version). A new attempt whose major
      version differs from the last attempt's fails the same way: a major bump means results that aren't comparable.
    - --force needs the last attempt to be complete, with its outputs still in place.
----------------------------------------------------------------------------------------
*/

// params whose change would make an attempt's results mean something else
def cpgIdentityParams() {
    return ['cohort', 'input', 'sg_map', 'dataset', 'accessLevel', 'outdir', 'gtf', 'gtf_name', 'genome', 'ucsc_fasta', 'cpg_container']
}

def cpgRunsFile() {
    return file("${params.outdir}/pipeline_info/cpg_runs.json")
}

def readCpgRuns() {
    def record = cpgRunsFile()
    return record.exists() ? new groovy.json.JsonSlurper().parseText(record.text) as List : []
}

def writeCpgRuns(List runs) {
    def record = cpgRunsFile()
    record.parent.mkdirs()
    record.text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(runs)) + '\n'
}

// the major part of a semantic version: '1' for '1.4.2'
def cpgMajor(version) {
    return version ? version.toString().tokenize('.')[0] : ''
}

def cpgRunId(guid, attempt) {
    return "${guid}_attempt${attempt}".toString()
}

// Where an attempt's per-dataset results are, from sg_map.tsv's projects (bin/store_drop_results.py's layout)
def cpgStoreRoots(String runId) {
    def level = params.accessLevel == 'test' ? 'test' : 'main'
    def datasets = file(params.sg_map).splitCsv(header: true, sep: '\t')
        .collect { row -> row.metamist_project.toString().replaceAll(/-test$/, '') }
        .unique()
        .sort()
    return datasets.collect { dataset -> "gs://cpg-${dataset}-${level}/transcriptome/drop/${params.cohort}/${runId}".toString() }
}

// Starts this run's attempt, or continues the last one on a plain resume. Fails on a changed IDENTITY param, and on
// --force without a complete last attempt whose outputs still exist. Returns the attempt's record
def startCpgRun(List forced, Closure storeRoots = { runId -> cpgStoreRoots(runId) }) {
    def runs = readCpgRuns()
    def last = runs ? runs[-1] : null
    def identity = cpgIdentityParams().collectEntries { name -> [name, params[name]?.toString()] }
    def guid = (params.arGuid ?: params.'ar-guid').toString()
    def version = params.cpg_version?.toString() ?: ''

    if (last) {
        def changed = identity.findAll { name, value -> last.identity[name] != value }
        if (changed) {
            error(
                "These params differ from attempt ${last.attempt} in ${cpgRunsFile()}, so its results would mean something else. " +
                "Start a fresh run with a new --outdir:\n" +
                changed.collect { name, value -> "  * ${name}: '${last.identity[name]}' -> '${value}'" }.join('\n')
            )
        }
    }
    if (forced) {
        if (!last || last.status != 'complete') {
            error("--force reruns stages of a complete attempt, but ${last ? "attempt ${last.attempt} is ${last.status}" : 'there is no earlier attempt'} (${cpgRunsFile()})")
        }
        def missing = storeRoots.call(last.run_id).findAll { root -> !file("${root}/outrider_results.tsv.gz").exists() }
        if (missing) {
            error("--force: attempt ${last.attempt}'s results are missing, so there's nothing safe to rerun from:\n" + missing.collect { root -> "  * ${root}" }.join('\n'))
        }
    }

    def attempt = !last ? 1 : (forced || !workflow.resume) ? last.attempt + 1 : last.attempt
    def continuing = last && attempt == last.attempt
    if (last && !continuing && last.cpg_version && cpgMajor(last.cpg_version) != cpgMajor(version)) {
        error(
            "CPG version ${version} is a major version on from attempt ${last.attempt}'s ${last.cpg_version} (${cpgRunsFile()}), " +
            "so its results aren't comparable. Start a fresh run with a new --outdir"
        )
    }
    def run = [
        attempt : attempt,
        run_id  : cpgRunId(guid, attempt),
        ar_guid : guid,
        // a plain resume continuing a forced attempt is still that forced attempt
        forced  : forced ?: (continuing ? (last.forced ?: []) : []),
        replaces: last && attempt > last.attempt ? last.run_id : (last?.replaces ?: ''),
        resumed : workflow.resume,
        session : workflow.sessionId.toString(),
        start   : workflow.start.toString(),
        commit  : workflow.commitId ?: '',
        cpg_version: version,
        identity: identity,
        status  : 'running',
    ]
    if (continuing) {
        runs[-1] = run
    } else {
        runs << run
    }
    writeCpgRuns(runs)
    log.info("CPG ${version} attempt ${attempt} (${run.run_id})${forced ? ", forcing ${forced.join(', ')}" : ''}${run.replaces ? ", replacing ${run.replaces}" : ''}")
    return run
}

// Records how the attempt ended: complete only when the whole run succeeded
def finishCpgRun(Map run, boolean success) {
    def runs = readCpgRuns()
    def index = runs.findLastIndexOf { entry -> entry.attempt == run.attempt }
    if (index < 0) {
        return
    }
    runs[index].status = success ? 'complete' : 'failed'
    runs[index].finish = new Date().toString()
    writeCpgRuns(runs)
}
