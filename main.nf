nextflow.enable.dsl=2
params.panel = null
params.outdir = 'local/nf'

process POLICY {
    cache 'deep'
    input:
    val mode
    path panel, name: 'panel.csv'
    path code

    output:
    tuple val(mode), path("${mode}.json")

    script:
    """
    python -B -m triage.flow ${mode} panel.csv
    """
}

process RECONCILE {
    cache 'deep'
    publishDir params.outdir, mode: 'copy', overwrite: true
    input:
    path results
    path panel, name: 'panel.csv'
    path code

    output:
    path 'verified.json'
    path 'replay/timeline.json'

    script:
    """
    python -B -m triage.flow verify panel.csv
    """
}

workflow {
    if (!params.panel) error 'Set --panel to a validated CSV file'
    panel = file(params.panel, checkIfExists: true)
    code = file("${projectDir}/triage")
    policies = POLICY(channel.of('absolute','relative'),panel,code)
    results = policies.map { mode, output -> output }.collect(sort: true)
    RECONCILE(results,panel,code)
}
