/*
 * BENCHMARK -- calls against the curated truth set, with the margin sweep.
 *
 * Two things come out of this and they answer different questions.
 *
 * The sweep (--sweep-margin, default 0:40:1) re-scores the candidate table at
 * every decoy bit-score margin in the range, which is how the default margin
 * of 10 gets justified or replaced.  It needs the candidates, not just the
 * calls, because a row rejected at margin 10 has to be re-admitted at margin
 * 5.
 *
 * The baselines (--baseline name=file) put CAULIFINDER and geNomad through
 * the same truth set so the comparison is like for like.  The claim under
 * test is narrow and should stay narrow in the write-up: not that vscan is
 * better at what those tools do, but that it recovers class II and episomal
 * material they are not built to see.  Both are param-gated (see their module
 * files) and simply absent from the command line when off.
 */
process BENCHMARK {
    publishDir "${params.outdir}/benchmark", mode: params.publish_mode

    // Resources: ESTIMATE.  The sweep is 41 re-classifications of the whole
    // pooled candidate table at the default step, so cost scales with survey
    // size rather than genome size; minutes for a pilot-sized table.
    cpus   1
    memory { 8.GB * task.attempt }
    time   { 4.h * task.attempt }

    input:
    path calls
    path candidates
    path truth
    path baseline_caulifinder, stageAs: 'baseline_caulifinder/*'
    path baseline_genomad,     stageAs: 'baseline_genomad/*'

    output:
    path "benchmark/", emit: results
    path "benchmark/pr_curve.tsv", emit: pr_curve, optional: true

    script:
    // Last path segment, not `.name`: for a stageAs'd path `.name` keeps the
    // staging subdirectory, so a `.name` comparison never excludes the
    // placeholder.  See the longer note in build_evidence.nf.
    def present = { f -> f && "${f}".tokenize('/').last() != 'no_file.txt' }
    def baselines = []
    if (present.call(baseline_caulifinder)) baselines << "--baseline caulifinder=${baseline_caulifinder}"
    if (present.call(baseline_genomad))     baselines << "--baseline genomad=${baseline_genomad}"
    def baseline_args = baselines.join(' \\\n        ')
    """
    set -euo pipefail

    mkdir -p benchmark

    PYTHONPATH=${params.classify_path}\${PYTHONPATH:+:\$PYTHONPATH} \\
    python3 -m vscan_classify.cli benchmark \\
        --calls ${calls} \\
        --truth ${truth} \\
        --out-dir benchmark \\
        --candidates ${candidates} \\
        --sweep-margin ${params.sweep_margin} \\
        ${baseline_args}
    """
}
