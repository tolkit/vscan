/*
 * ASSEMBLY_ARM -- screen published genome assemblies.
 *
 * This is the arm that repeats what existing surveys do, and it is here as
 * the control rather than as the result: it is how the pilot shows what the
 * published assemblies contain, so that anything the read arm finds and this
 * arm misses is attributable to assembly curation rather than to a difference
 * in method, library or threshold.  Both arms share SCREEN -- same hallmark
 * library, same decoy gate, same classifier -- and differ only in the
 * sequence handed to it.
 *
 * Channels obtainable here:
 *   host flank      yes, but the candidate's own position in the assembly is
 *                   a trivial self hit and has to be discounted (see
 *                   modules/local/map_to_host.nf)
 *   circularity     no.  The assembler has already collapsed tandem copies.
 *   coverage        only when the samplesheet also gives a reads path
 *   ORF integrity   yes
 *   inverted repeat yes, when the gate is open
 *   methylation     only with a samplesheet bam, and when the gate is open
 *   presence/absence, sRNA: whatever the samplesheet supplies
 */

include { SCREEN as SCREEN_ASSEMBLY } from './screen.nf'

workflow ASSEMBLY_ARM {
    take:
    ch_samples            // [ meta, files ] with meta.arm == 'assembly'
    ch_profiles_i
    ch_profiles_ii
    ch_profiles_vii
    ch_decoys
    ch_reference_unit
    ch_reference_proteins

    main:
    SCREEN_ASSEMBLY(
        ch_samples,
        ch_profiles_i,
        ch_profiles_ii,
        ch_profiles_vii,
        ch_decoys,
        ch_reference_unit,
        ch_reference_proteins
    )

    emit:
    candidates = SCREEN_ASSEMBLY.out.candidates
    calls      = SCREEN_ASSEMBLY.out.calls
    rejected   = SCREEN_ASSEMBLY.out.rejected
    summary    = SCREEN_ASSEMBLY.out.summary
    loci       = SCREEN_ASSEMBLY.out.loci
    screened   = SCREEN_ASSEMBLY.out.screened
    genomes    = SCREEN_ASSEMBLY.out.genomes
    genome_metrics = SCREEN_ASSEMBLY.out.genome_metrics
}
