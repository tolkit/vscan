/*
 * HMMSEARCH_DECOYS -- the same protein set against the decoy library.
 *
 * This is the specificity gate, and it is the reason the pilot can make a
 * claim about host sequence that mimics a viral hallmark: LTR retrotransposon
 * and Metaviridae reverse transcriptases (which look like class VII RT),
 * helitron HUH endonucleases (which look like class II Rep), and Polinton
 * capsid and packaging genes (which look like class I structural proteins).
 *
 * A candidate must beat its best decoy hit by params.min_margin bits before
 * CLASSIFY will label it; the arithmetic lives in the Python package, this
 * process only has to produce the competing scores on the same profiles,
 * same proteins, same e-value thresholds.
 */
process HMMSEARCH_DECOYS {
    tag "${meta.id}"

    publishDir "${params.outdir}/${meta.id}/hmmsearch", mode: params.publish_mode

    // Resources: ESTIMATE.  Same shape as HMMSEARCH_PROFILES; the decoy
    // library is expected to be the smaller of the two, so this one should
    // finish first.  Kept identical so neither search is the odd one out when
    // the trace is read for the per-genome cost.
    cpus   8
    memory { 16.GB * task.attempt }
    time   { 24.h * task.attempt }

    input:
    tuple val(meta), path(proteins)
    path decoy_library

    output:
    tuple val(meta), path("${meta.id}.decoys.domtbl.tsv"), emit: decoys
    path "${meta.id}.decoys.hmmsearch.log"

    script:
    def prefix = meta.id
    """
    set -euo pipefail

    hmmsearch \\
        --cpu ${task.cpus} \\
        -E ${params.hmm_evalue} \\
        --domE ${params.hmm_dom_evalue} \\
        --domtblout ${prefix}.decoys.domtbl.tsv \\
        ${decoy_library} \\
        ${proteins} \\
        > ${prefix}.decoys.hmmsearch.log
    """
}
