/*
 * TRANSLATE -- ORF prediction over the sequence being screened.
 *
 * Feeds two things: the protein set that hmmsearch looks for hallmarks in,
 * and (via its coordinates) the ORF-integrity channel.
 *
 * Settings and why:
 *   -p meta   anonymous mode.  The input is either a HiFi read (~20 kb, a
 *             viral unit possibly running off both ends) or a contig window,
 *             never a finished prokaryotic genome, so the normal training
 *             pass has nothing to train on.  -p meta uses the pre-computed
 *             models instead and will call genes on sequences of this length.
 *   no -c     open ends are allowed.  A viral segment truncated by the read
 *             end must still yield a partial ORF -- a hallmark half-present
 *             at a read end is exactly the evidence this pilot is after.
 *   -m        do not build genes across runs of N.  Matters for the assembly
 *             arm, where scaffold gaps would otherwise produce ORFs that span
 *             a gap and then look frameshifted downstream.
 *   -q        quiet; the per-sequence chatter is useless over a read set.
 *
 * Caveat worth keeping in view: prodigal's models are prokaryotic.  It is
 * used here as a fast, uniform six-frame gene caller for hallmark detection
 * of long ORFs (class I capsids/polymerases, class VII ORFs), not as the
 * final word on gene structure.  The ORF-integrity channel therefore
 * corroborates it against reference proteins rather than trusting it alone.
 */
process TRANSLATE {
    tag "${meta.id}"

    publishDir "${params.outdir}/${meta.id}/translate", mode: params.publish_mode

    // Resources: ESTIMATE.  prodigal 2.6.3 is single threaded, so cpus is 1
    // and wall time is the thing to watch: on the order of a minute per
    // 100 Mbp of input, i.e. hours for a whole HiFi read set.  Memory is
    // small and roughly flat in -p meta mode (it does not hold the input).
    // This process is expected to be the wall-clock bottleneck of the read
    // arm; calibrate from the trace file and, if it dominates, split the
    // reads with `seqkit split2` and scatter.
    cpus   1
    memory { 8.GB * task.attempt }
    time   { 12.h * task.attempt }

    input:
    tuple val(meta), path(seqs)

    output:
    tuple val(meta), path("${meta.id}.proteins.faa"), emit: proteins
    tuple val(meta), path("${meta.id}.genes.gff"),    emit: gff
    tuple val(meta), path("${meta.id}.screen.fa"),    emit: fasta

    script:
    def prefix = meta.id
    """
    # prodigal reads plain uncompressed FASTA only, and the read arm is handed
    # FASTQ (usually gzipped).  Normalise once, here, and pass the normalised
    # FASTA downstream so no other process has to repeat the guess.
    case "${seqs}" in
        *.fastq|*.fq|*.fastq.gz|*.fq.gz)
            seqkit fq2fa --threads ${task.cpus} "${seqs}" -o ${prefix}.screen.fa
            ;;
        *)
            seqkit seq --threads ${task.cpus} "${seqs}" -o ${prefix}.screen.fa
            ;;
    esac

    prodigal \\
        -p meta \\
        -m \\
        -q \\
        -i ${prefix}.screen.fa \\
        -a ${prefix}.proteins.faa \\
        -d ${prefix}.genes.fna \\
        -f gff \\
        -o ${prefix}.genes.gff
    """
}
