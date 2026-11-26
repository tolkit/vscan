/*
 * MAP_TO_HOST -- candidate sequences against the host assembly, PAF out.
 *
 * This is the host-flanking channel: within one read, does host sequence sit
 * on BOTH sides of the viral segment?  Both flanks means the read crosses two
 * virus-host junctions and the element is integrated in that individual's
 * genome; one flank is ambiguous (could be a chimeric read or a junction at
 * the read end); no flank, in a read that also looks circular, is the
 * episomal case.
 *
 * Preset by arm:
 *   read      map-hifi, the preset minimap2 documents for HiFi reads.
 *   assembly  asm5, because the candidate window was cut out of this very
 *             assembly and will align to it at ~100% identity.
 *
 * Consequence for the assembly arm, and it matters: the candidate's own locus
 * will always align to its own position in the host assembly.  That self hit
 * is not evidence of anything and has to be discounted -- the PAF carries the
 * target name and coordinates, and the locus_id carries the source seq_id and
 * span, so `evidence` has what it needs to drop it.  Noted in README.md under
 * "open interfaces" because the workflow cannot enforce it.
 */
process MAP_TO_HOST {
    tag "${meta.id}"

    publishDir "${params.outdir}/${meta.id}/flanks", mode: params.publish_mode

    // Resources: ESTIMATE.  Memory is dominated by the minimap2 index of the
    // host assembly, roughly 1 GB per 100 Mbp of reference with the default
    // k/w, so ~30 GB for a 3 Gbp plant genome built in one part (see -I
    // below); 48 GB leaves headroom for the larger genomes in the survey.
    // The query side is tiny (candidate loci only), so this is index-build
    // bound and 8 threads is plenty.
    cpus   8
    memory { 48.GB * task.attempt }
    time   { 12.h * task.attempt }

    input:
    tuple val(meta), path(candidates), path(host_assembly)

    output:
    tuple val(meta), path("${meta.id}.flanks.paf"), emit: paf

    script:
    def prefix = meta.id
    def preset = meta.arm == 'read' ? 'map-hifi' : 'asm5'
    """
    set -euo pipefail

    # -I keeps the whole reference in a single index part.  Without it
    # minimap2 splits a multi-Gbp genome and emits one PAF block per part,
    # which breaks the "best target hit per query" reading downstream.
    # --secondary=no: one placement per query interval is what a junction
    # call needs; -N 5 keeps a few alternative chains per query so a locus in
    # a recently duplicated region is not silently unplaced.
    minimap2 \\
        -t ${task.cpus} \\
        -x ${preset} \\
        -I ${params.minimap2_index_size} \\
        -c \\
        --secondary=no \\
        -N 5 \\
        ${host_assembly} \\
        ${candidates} \\
        > ${prefix}.flanks.paf
    """
}
