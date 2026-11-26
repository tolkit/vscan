/*
 * BASELINE_GENOMAD -- the same truth set through geNomad.
 *
 * geNomad is a general virus and plasmid identifier, trained and benchmarked
 * on microbial and metagenomic sequence.  Pointed at a plant genome it is a
 * fair representative of "what a current general-purpose tool finds", which
 * is the comparison a reviewer will ask for.  Again the claim stays narrow:
 * the question is what it does NOT report -- class II CRESS-like material
 * among host sequence, and episomal sequence that only exists in the raw
 * reads -- not whether its scores are good on what it was built for.
 *
 *  ##  GATED OFF: params.run_baseline_genomad, default false.  ##
 *
 * geNomad is NOT available as an environment module on this farm, and it
 * needs its own downloaded database (params.genomad_db).  The `end-to-end`
 * invocation below is the documented one; --splits bounds peak memory by
 * chunking the HMM search, which is what a plant-sized input needs.
 *
 * To enable: install geNomad (conda or pip into its own environment),
 * download the database with `genomad download-database`, point
 * --genomad_db at it, make the executable visible to this process, and set
 * --run_baseline_genomad.  Nothing is downloaded by this workflow.
 */
process BASELINE_GENOMAD {
    tag "${meta.id}"

    publishDir "${params.outdir}/${meta.id}/baselines", mode: params.publish_mode

    // Resources: ESTIMATE, loose -- never run here.  geNomad's annotation
    // stage is an hmmsearch against a large marker set, so it is sized like
    // HMMSEARCH_PROFILES scaled to a whole assembly: 16 cores, 64 GB, and
    // --splits to keep it inside that.  Calibrate from the trace.
    cpus   16
    memory { 64.GB * task.attempt }
    time   { 24.h * task.attempt }

    input:
    tuple val(meta), path(sequences)
    path genomad_db

    output:
    tuple val(meta), path("${meta.id}.genomad_hits.tsv"), emit: hits
    path "genomad_${meta.id}/", emit: workdir

    script:
    def prefix = meta.id
    """
    set -euo pipefail

    genomad end-to-end \\
        --cleanup \\
        --splits ${task.cpus} \\
        --threads ${task.cpus} \\
        ${sequences} \\
        genomad_${prefix} \\
        ${genomad_db}

    # geNomad writes <input>_summary/<input>_virus_summary.tsv.  Keep the
    # columns a baseline comparison needs; the benchmark subcommand is handed
    # this file via --baseline genomad=<file>.
    summary=\$(find genomad_${prefix} -name '*_virus_summary.tsv' | head -n 1)
    if [ -z "\${summary}" ]; then
        echo "ERROR: geNomad produced no virus summary under genomad_${prefix}" >&2
        exit 1
    fi
    awk -v OFS='\\t' -F'\\t' '
        NR == 1 { print "seq_id", "length", "topology", "score", "taxonomy"; next }
        { print \$1, \$2, \$5, \$7, \$11 }
    ' "\${summary}" > ${prefix}.genomad_hits.tsv
    """
}
