/*
 * PLOT_PR and PLOT_LOD -- the two figures the pilot reports.
 *
 * Both are produced by the Python package rather than by a plotting script
 * here, so that the figure and the table behind it can never disagree.  The
 * paths printed at the end of a run are the ones to look at with `figs -w`.
 */
process PLOT_PR {
    publishDir "${params.outdir}/figures", mode: params.publish_mode

    // Resources: ESTIMATE.  One matplotlib figure.
    cpus   1
    memory { 4.GB * task.attempt }
    time   { 30.m * task.attempt }

    input:
    path pr_curve

    output:
    path "pr_curve.png", emit: png

    script:
    """
    set -euo pipefail

    PYTHONPATH=${params.classify_path}\${PYTHONPATH:+:\$PYTHONPATH} \\
    MPLBACKEND=Agg \\
    python3 -m vscan_classify.cli plot pr \\
        --metrics ${pr_curve} \\
        --out pr_curve.png
    """
}

process PLOT_LOD {
    publishDir "${params.outdir}/figures", mode: params.publish_mode

    // Resources: ESTIMATE.  One matplotlib figure.
    cpus   1
    memory { 4.GB * task.attempt }
    time   { 30.m * task.attempt }

    input:
    path lod_curve

    output:
    path "lod_curve.png", emit: png

    script:
    """
    set -euo pipefail

    PYTHONPATH=${params.classify_path}\${PYTHONPATH:+:\$PYTHONPATH} \\
    MPLBACKEND=Agg \\
    python3 -m vscan_classify.cli plot lod \\
        --curve ${lod_curve} \\
        --out lod_curve.png
    """
}
