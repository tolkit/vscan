/*
 * EXTRACT_CANDIDATES -- turn hallmark hits into candidate loci: a BED, a
 * locus table and the sequence of each locus with its flanks.
 *
 * Not in the original process list, but every downstream evidence channel
 * needs it: depth has to be measured somewhere, flanks have to be mapped from
 * somewhere, inverted repeats have to be annotated in something.
 *
 * The locus definition is a contract with the Python package.  Here it is:
 *
 *   locus_id = <sample_id>__<seq_id>__<start>_<end>     (1-based inclusive)
 *   start/end = the hallmark ORF's nucleotide span on the parent sequence,
 *               widened by params.flank_bp either side and clipped to the
 *               ends of the parent sequence.
 *
 * On a 20 kb HiFi read the default 20 kb flank means the whole read is kept,
 * which is what the read arm wants: the classification evidence -- a complete
 * 2.7 kb circle tandemly repeated, or a viral segment with host sequence on
 * both sides -- is inside the single read and must not be cut out of it.
 * On an assembly contig the same rule gives a bounded window rather than a
 * whole chromosome.
 *
 * `vscan_classify.cli evidence` re-derives loci from --hits itself, so the two
 * implementations have to agree.  See README.md, "open interfaces": the clean
 * fix is a `vscan_classify.cli loci` subcommand owning this definition, with
 * this process calling it instead of bin/candidate_loci.py.
 */
process EXTRACT_CANDIDATES {
    tag "${meta.id}"

    publishDir "${params.outdir}/${meta.id}/candidates", mode: params.publish_mode

    // Resources: ESTIMATE.  One seqkit pass over the screened sequence plus a
    // domtblout-sized table in memory.  Single core: seqkit subseq is IO
    // bound at this size and the input is already on Lustre.
    cpus   1
    memory { 4.GB * task.attempt }
    time   { 2.h * task.attempt }

    input:
    tuple val(meta), path(proteins), path(screen_fasta), path(hits), path(profile_classes), path(decoys)

    output:
    tuple val(meta), path("${meta.id}.loci.bed"),          emit: bed
    tuple val(meta), path("${meta.id}.flanks.bed"),        emit: flanks_bed
    tuple val(meta), path("${meta.id}.loci.tsv"),          emit: table
    tuple val(meta), path("${meta.id}.candidates.fa"),     emit: fasta
    tuple val(meta), path("${meta.id}.loci_rejected.tsv"), emit: rejected

    script:
    def prefix = meta.id
    """
    set -euo pipefail

    # Parent sequence lengths, so the flank window is clipped instead of
    # running off the end of a read.
    seqkit fx2tab --name --only-id --length ${screen_fasta} > ${prefix}.lengths.tsv

    # candidate_loci.py maps each hallmark domain hit from protein coordinates
    # back to the parent nucleotide sequence, using the "# start # end #
    # strand" fields prodigal writes into its FASTA headers, then applies the
    # locus definition above.  It writes BED (0-based half-open, locus_id in
    # column 4) and the locus table that becomes the spine of candidates.tsv.
    candidate_loci.py loci \\
        --hits ${hits} \\
        --proteins ${proteins} \\
        --lengths ${prefix}.lengths.tsv \\
        --profile-classes ${profile_classes} \\
        --sample-id ${meta.id} \\
        --species '${meta.species}' \\
        --taxid '${meta.taxid}' \\
        --assembly-accession '${meta.accession}' \\
        --arm ${meta.arm} \\
        --flank ${params.flank_bp} \\
        --decoys ${decoys} \\
        --min-margin ${params.min_margin} \\
        --out-bed ${prefix}.loci.bed \\
        --out-flanks ${prefix}.flanks.bed \\
        --out-table ${prefix}.loci.tsv \\
        --out-rejected ${prefix}.loci_rejected.tsv

    # seqkit names a BED subsequence after its coordinates, not after the BED
    # name column, so the records are renamed to the locus_id afterwards: every
    # later file in the pipeline keys on that one string.
    if [ -s ${prefix}.loci.bed ]; then
        seqkit subseq --bed ${prefix}.loci.bed ${screen_fasta} > ${prefix}.subseq.fa
        candidate_loci.py rename \\
            --fasta ${prefix}.subseq.fa \\
            --bed ${prefix}.loci.bed \\
            --out ${prefix}.candidates.fa
        rm -f ${prefix}.subseq.fa
    else
        # No hallmark hit survived the e-value threshold.  An empty candidate
        # file is a real result and must flow on: the sample still appears in
        # the trace, in the benchmark denominator and in the survey count.
        : > ${prefix}.candidates.fa
    fi
    """
}
