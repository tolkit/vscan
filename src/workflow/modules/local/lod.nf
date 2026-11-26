/*
 * LOD -- recall against viral abundance, and the abundance at which recall
 * reaches params.target_recall.
 *
 * Consumes the spike-in results table built by SPIKEIN_TABLE from the blind
 * re-runs.  This is the number that bounds every negative result in the
 * survey: "absent" only means "absent above the limit of detection", and this
 * process is where that limit comes from.
 */
process LOD {
    publishDir "${params.outdir}/lod", mode: params.publish_mode

    // Resources: ESTIMATE.  Curve fitting over a table with one row per
    // spike-in point; seconds.
    cpus   1
    memory { 4.GB * task.attempt }
    time   { 1.h * task.attempt }

    input:
    path spike_in_results

    output:
    path "lod/", emit: results
    path "lod/lod_curve.tsv", emit: curve, optional: true

    script:
    """
    set -euo pipefail

    mkdir -p lod

    PYTHONPATH=${params.classify_path}\${PYTHONPATH:+:\$PYTHONPATH} \\
    python3 -m vscan_classify.cli lod \\
        --spike-ins ${spike_in_results} \\
        --out-dir lod \\
        --target-recall ${params.target_recall}
    """
}
