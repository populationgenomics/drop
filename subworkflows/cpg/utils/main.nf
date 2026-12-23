/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CPG: checks for the CPG entry points (cpg_main.nf, prepare.nf)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    The CPG params live in conf/cpg.config and assets/schema_cpg.json, not in upstream's nextflow.config and
    nextflow_schema.json. conf/cpg.config tells nf-schema to ignore them, and validateCpgParams() checks them
    here instead: nf-schema can't validate one schema's params against another schema, or $ref another file.
----------------------------------------------------------------------------------------
*/

// Every CPG param that is set, against its type, enum, pattern and minimum in assets/schema_cpg.json.
// Fails the run with every problem at once
def validateCpgParams() {
    def schema = new groovy.json.JsonSlurper().parseText(file("${projectDir}/assets/schema_cpg.json").text)
    def properties = schema['$defs'].collectEntries { _group, definition -> definition.properties ?: [:] }
    def errors = properties.collect { name, spec -> cpgParamError(name, params[name], spec) }.findAll { error -> error }
    if (errors) {
        error("Invalid CPG parameters (assets/schema_cpg.json):\n" + errors.collect { e -> "  * ${e}" }.join('\n'))
    }
}

def cpgParamError(name, value, spec) {
    if (value == null) {
        return null
    }
    def types = [
        string : { v -> v instanceof CharSequence },
        integer: { v -> v instanceof Integer || v instanceof Long || v instanceof BigInteger },
        number : { v -> v instanceof Number },
        boolean: { v -> v instanceof Boolean },
        object : { v -> v instanceof Map },
    ]
    def allowed = spec.type instanceof List ? spec.type : [spec.type]
    if (spec.type && !allowed.any { type -> types[type]?.call(value) }) {
        return "--${name}: expected ${allowed.join(' or ')}, got '${value}'"
    }
    if (spec['enum'] && !(value in spec['enum'])) {
        return "--${name}: must be one of ${spec['enum'].join(', ')}, got '${value}'"
    }
    if (spec.pattern && value instanceof CharSequence && !(value =~ spec.pattern).find()) {
        return "--${name}: must match ${spec.pattern}, got '${value}'"
    }
    if (spec.minimum != null && value instanceof Number && value < spec.minimum) {
        return "--${name}: must be at least ${spec.minimum}, got ${value}"
    }
    return null
}

// What cpg_main.nf needs on top of valid params: an analysis-runner launch with its Metamist inputs, and a cohort
// that is one DROP group, with OUTRIDER and FRASER both run on it (prepare.nf builds it so). Fails with every
// problem at once
def checkCpgRun() {
    def errors = []
    if (!(params.arGuid ?: params.'ar-guid')) {
        errors << "no analysis-runner GUID (ar-guid): cpg_main.nf runs through analysis-runner, which loads conf/cpg.config"
    }
    def missing = ['cohort', 'sg_map', 'dataset', 'accessLevel'].findAll { name -> !params[name] }
    if (missing) {
        errors << "missing: ${missing.collect { name -> "--${name}" }.join(', ')}"
    }
    if (params.ae_skip || params.as_skip) {
        errors << "OUTRIDER and FRASER must both run: remove ae_skip / as_skip"
    }
    if (params.ae_groups || params.as_groups) {
        errors << "the cohort is one DROP group and both analyses run on it: remove ae_groups / as_groups"
    }
    if (params.input) {
        def groups = cpgDropGroups()
        if (groups.size() != 1) {
            errors << "the sample sheet must have exactly one DROP_GROUP (prepare.nf makes one cohort one group), found: ${groups.join(', ') ?: 'none'}"
        }
    }
    if (errors) {
        error("cpg_main.nf can't run:\n" + errors.collect { e -> "  * ${e}" }.join('\n'))
    }
}

// The sample sheet's DROP groups (--input). prepare.nf makes one cohort one group; checkCpgRun() fails otherwise
def cpgDropGroups() {
    return file(params.input).splitCsv(header: true, sep: '\t')
        .collectMany { row -> (row.DROP_GROUP ?: '').tokenize(',') }
        .unique()
        .sort()
}
