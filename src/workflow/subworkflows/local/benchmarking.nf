/*
 * BENCHMARKING -- pool the per-sample calls, run the baselines, score
 * everything against the curated truth set, and draw the PR curve.
 *
 * Runs only when params.truth is given: without a truth set there is nothing
 * to score against, and a survey run without one is a perfectly valid use of
 * the pipeline.
 *
 * The baselines are run on the same inputs as vscan itself so that the
 * comparison is like for like.  Both are param-gated because neither tool is
 * installed on this farm (see their module files); with the gates shut, the
 * benchmark still runs and simply reports no baseline columns.
 */

include { BASELINE_CAULIFINDER } from '../../modules/local/baseline_caulifinder.nf'
include { BASELINE_GENOMAD     } from '../../modules/local/baseline_genomad.nf'
include { BENCHMARK            } from '../../modules/local/benchmark.nf'
include { PLOT_PR              } from '../../modules/local/plots.nf'

workflow BENCHMARKING {
    take:
    ch_calls        // [ meta, calls.tsv ]      from both arms
    ch_candidates   // [ meta, candidates.tsv ] from both arms
    ch_samples      // [ meta, files ]          from both arms
    ch_truth        // value channel: truth set TSV

    main:
    def no_file = file("${projectDir}/assets/no_file.txt")

    // One pooled table each, headers de-duplicated.  collectFile rather than
    // a cat process: no scheduling a job to concatenate text files.
    ch_pooled_calls = ch_calls
        .map { _meta, f -> f }
        .collectFile(name: 'calls.pooled.tsv', keepHeader: true, skip: 1, sort: true)

    ch_pooled_candidates = ch_candidates
        .map { _meta, f -> f }
        .collectFile(name: 'candidates.pooled.tsv', keepHeader: true, skip: 1, sort: true)

    // ------------------------------------------------------------ baselines
    // Both baselines are given the same sequence the arm screened: the
    // assembly for an assembly-arm sample, the reads for a read-arm sample.
    // That is the comparison that matters -- geNomad and CAULIFINDER are
    // assembly-oriented, and what they do not report from a read set is
    // precisely the gap the read arm is claimed to fill.
    ch_baseline_in = params.run_baseline_caulifinder || params.run_baseline_genomad
        ? ch_samples.map { meta, files -> tuple(meta, files.screen) }
        : channel.empty()

    ch_caulifinder = channel.empty()
    if (params.run_baseline_caulifinder) {
        BASELINE_CAULIFINDER(ch_baseline_in)
        ch_caulifinder = BASELINE_CAULIFINDER.out.hits
            .map { _meta, f -> f }
            .collectFile(name: 'caulifinder_hits.tsv', keepHeader: true, skip: 1, sort: true)
    }

    ch_genomad = channel.empty()
    if (params.run_baseline_genomad) {
        if (!params.genomad_db) {
            error "--run_baseline_genomad needs --genomad_db pointing at a downloaded geNomad database"
        }
        BASELINE_GENOMAD(ch_baseline_in, file(params.genomad_db, checkIfExists: true))
        ch_genomad = BASELINE_GENOMAD.out.hits
            .map { _meta, f -> f }
            .collectFile(name: 'genomad_hits.tsv', keepHeader: true, skip: 1, sort: true)
    }

    // ------------------------------------------------------------ scoring
    BENCHMARK(
        ch_pooled_calls,
        ch_pooled_candidates,
        ch_truth,
        ch_caulifinder.ifEmpty(no_file),
        ch_genomad.ifEmpty(no_file)
    )

    PLOT_PR(BENCHMARK.out.pr_curve)

    emit:
    results  = BENCHMARK.out.results
    pr_curve = BENCHMARK.out.pr_curve
    figure   = PLOT_PR.out.png
}
