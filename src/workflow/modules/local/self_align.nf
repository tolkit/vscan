/*
 * SELF_ALIGN -- candidate read against itself (or against a reference unit),
 * PAF out, for the circularity channel.
 *
 * What this channel is for: a 20 kb HiFi read can carry a complete 2.7 kb
 * circular genome several times over.  Head-to-tail tandem copies within one
 * read are the signature of a rolling-circle replicating episome, and a
 * single junction that joins the two ends of one unit is the signature of a
 * circular molecule.  Neither is visible once the assembler has collapsed the
 * read into a contig, which is why this is a read-arm channel.
 *
 * Why the sequence is duplicated under a new name: minimap2's all-vs-all
 * presets include -X, which skips self and dual mappings -- exactly the
 * alignments wanted here.  Renaming one copy makes the self comparison an
 * ordinary query-target pair again.  -P retains all chains instead of keeping
 * one primary, so every tandem copy appears as its own PAF record and the
 * copy number is countable.
 *
 * With params.self_align_reference set, the candidates are aligned to that
 * FASTA of reference units instead, which gives copy number against a known
 * unit length rather than against the read's own internal repeat structure.
 */
process SELF_ALIGN {
    tag "${meta.id}"

    publishDir "${params.outdir}/${meta.id}/circularity", mode: params.publish_mode

    // Resources: ESTIMATE, and the estimate depends on the margin gate.
    //
    // Query and target are both the candidate set, and `-P --dual=yes -N 50`
    // keeps every secondary alignment, so cost grows with the square of that
    // set.  This is only the cheapest alignment step while the gate upstream
    // in EXTRACT_CANDIDATES keeps the set small.  Before the gate moved there,
    // candidates ran to 44-282 Mbp per sample and three read samples were
    // killed by TERM_RUNLIMIT at four hours.  If that returns, look first at
    // how many loci cleared the margin, not at this time directive.
    //
    // 4 threads, 8 GB; expect peak_rss well under that in the trace.
    cpus   4
    memory { 8.GB * task.attempt }
    time   { 4.h * task.attempt }

    input:
    tuple val(meta), path(candidates)
    path reference_unit   // assets/no_file.txt when params.self_align_reference is unset

    output:
    tuple val(meta), path("${meta.id}.self.paf"), emit: paf

    script:
    def prefix    = meta.id
    def use_ref   = reference_unit.name != 'no_file.txt'
    def target    = use_ref ? "${reference_unit}" : "${prefix}.selfcopy.fa"
    def make_copy = use_ref ? '' : """
    # Append a suffix to the first token of each header only, so the record ID
    # changes while the description is left intact.
    awk '/^>/ { sub(/^>[^ \\t]+/, "&_selfcopy") } { print }' ${candidates} > ${prefix}.selfcopy.fa
    """
    """
    set -euo pipefail
    ${make_copy}
    minimap2 \\
        -t ${task.cpus} \\
        -x map-hifi \\
        -c \\
        -P \\
        --dual=yes \\
        -N 50 \\
        ${target} \\
        ${candidates} \\
        > ${prefix}.self.paf
    """
}
