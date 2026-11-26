/*
 * BASELINE_CAULIFINDER -- the same truth set through CAULIFINDER.
 *
 * CAULIFINDER is built for endogenous caulimovirid (class VII) elements in
 * plant assemblies, which is one corner of what this pilot screens for.
 * Running it on the same inputs is the only way to say where vscan agrees
 * with existing practice and where it adds something -- the interesting cells
 * of that comparison being class II (CRESS) material and episomal sequence
 * present in reads but absent from the assembly, neither of which an
 * assembly-oriented caulimovirid finder is built to report.
 *
 *  ##  GATED OFF: params.run_baseline_caulifinder, default false.  ##
 *
 * CAULIFINDER is NOT available as an environment module on this farm.  The
 * invocation below is written out but its FLAG NAMES ARE PROVISIONAL and must
 * be checked against the installed release before the gate is opened:
 * CAULIFINDER is distributed as a Snakemake-based pipeline with a
 * configuration file, so the entry point may be `snakemake --configfile ...`
 * against its own repository rather than a single executable, in which case
 * the script below becomes a config write plus that call.  Do not open the
 * gate on the assumption that these flags are right.
 *
 * To enable: install CAULIFINDER and its reference data, give this process
 * the tool on PATH (module directive in conf/farm.config, or an absolute path
 * via a param), confirm the interface, and set --run_baseline_caulifinder.
 */
process BASELINE_CAULIFINDER {
    tag "${meta.id}"

    publishDir "${params.outdir}/${meta.id}/baselines", mode: params.publish_mode

    // Resources: ESTIMATE, loose -- never run here.  An assembly-scale
    // homology search plus clustering over a plant genome; sized like
    // MAP_TO_HOST rather than like a table join.
    cpus   8
    memory { 32.GB * task.attempt }
    time   { 24.h * task.attempt }

    input:
    tuple val(meta), path(assembly)

    output:
    tuple val(meta), path("${meta.id}.caulifinder_hits.tsv"), emit: hits
    path "caulifinder_${meta.id}/", emit: workdir

    script:
    def prefix = meta.id
    """
    set -euo pipefail

    mkdir -p caulifinder_${prefix}

    # PROVISIONAL INTERFACE -- see the header comment.
    caulifinder \\
        --genome ${assembly} \\
        --outdir caulifinder_${prefix} \\
        --threads ${task.cpus}

    # Reduce whatever CAULIFINDER reports to the two columns the benchmark
    # needs from a baseline: the sequence it called and the score it gave.
    # The exact source filename depends on the release, hence the search
    # rather than a hard-coded path.
    find caulifinder_${prefix} -name '*.tsv' -o -name '*.bed' \\
        | head -n 1 \\
        | xargs -r awk -v OFS='\\t' 'NR == 1 { print "seq_id", "start", "end", "score"; next } { print \$1, \$2, \$3, \$5 }' \\
        > ${prefix}.caulifinder_hits.tsv
    """
}
