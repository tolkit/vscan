/*
 * READ_ARM -- screen raw PacBio HiFi reads.  This is the novel arm.
 *
 * Why it exists: assembly curation removes non-target sequence, so a virus
 * that was episomal in the sequenced tissue is often present in the raw reads
 * and absent from the published assembly.  Screening the reads is the only
 * way to see it, and the evidence needed to classify it is contained within
 * single reads -- a 20 kb read can carry a complete 2.7 kb circular genome
 * several times over, or carry a viral segment with host sequence on both
 * sides.  That is why EXTRACT_CANDIDATES keeps the whole read rather than
 * trimming to the hallmark hit, and why SELF_ALIGN only runs here.
 *
 * Channels obtainable here:
 *   host flank      yes, and non-trivially: a host match either side of the
 *                   viral segment within one read is a junction pair
 *   circularity     yes, from the read's self-alignment
 *   coverage        yes
 *   ORF integrity   yes
 *   inverted repeat yes, when the gate is open
 *   methylation     only with a samplesheet bam retaining MM/ML, and when the
 *                   gate is open
 *   presence/absence, sRNA: whatever the samplesheet supplies
 *
 * This subworkflow is also what the spike-in experiment re-runs, aliased, on
 * read sets with simulated viral reads injected (see spike_in_lod.nf).
 */

include { SCREEN as SCREEN_READS } from './screen.nf'

workflow READ_ARM {
    take:
    ch_samples            // [ meta, files ] with meta.arm == 'read'
    ch_profiles_i
    ch_profiles_ii
    ch_profiles_vii
    ch_decoys
    ch_reference_unit
    ch_reference_proteins

    main:
    SCREEN_READS(
        ch_samples,
        ch_profiles_i,
        ch_profiles_ii,
        ch_profiles_vii,
        ch_decoys,
        ch_reference_unit,
        ch_reference_proteins
    )

    emit:
    candidates = SCREEN_READS.out.candidates
    calls      = SCREEN_READS.out.calls
    rejected   = SCREEN_READS.out.rejected
    summary    = SCREEN_READS.out.summary
    loci       = SCREEN_READS.out.loci
    screened   = SCREEN_READS.out.screened
    genomes    = SCREEN_READS.out.genomes
    genome_metrics = SCREEN_READS.out.genome_metrics
}
