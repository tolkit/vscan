/*
 * CLASSIFY -- fossil / integrated-reactivatable / episomal, per locus.
 *
 * --min-margin is the specificity gate: a candidate must beat its best decoy
 * hit by this many bits before it is classified at all.  Rows that do not are
 * written to the rejected table rather than dropped, because the rejected
 * table is what the margin sweep in BENCHMARK re-scores -- the gate's
 * threshold is an empirical question, not a constant, and the sweep is how it
 * gets answered.
 */
process CLASSIFY {
    tag "${meta.id}"

    publishDir "${params.outdir}/${meta.id}/calls", mode: params.publish_mode

    // Resources: ESTIMATE.  Row-wise reasoning over one sample's candidate
    // table; seconds.
    cpus   1
    memory { 2.GB * task.attempt }
    time   { 1.h * task.attempt }

    input:
    tuple val(meta), path(candidates)

    output:
    tuple val(meta), path("${meta.id}.calls.tsv"),    emit: calls
    tuple val(meta), path("${meta.id}.rejected.tsv"), emit: rejected
    tuple val(meta), path("${meta.id}.summary.json"), emit: summary

    script:
    def prefix = meta.id
    """
    set -euo pipefail

    PYTHONPATH=${params.classify_path}\${PYTHONPATH:+:\$PYTHONPATH} \\
    python3 -m vscan_classify.cli classify \\
        --candidates ${candidates} \\
        --out ${prefix}.calls.tsv \\
        --rejected ${prefix}.rejected.tsv \\
        --min-margin ${params.min_margin} \\
        --summary ${prefix}.summary.json
    """
}
