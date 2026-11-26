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
 * prodigal also refuses any sequence over 32 Mbp, which whole plant
 * chromosomes exceed, so over-long sequences are windowed for the prodigal
 * call and the coordinates are put back afterwards.  See the script body.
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

    # prodigal refuses any single sequence over 32 Mbp, and plant chromosomes
    # are routinely bigger: of the five test assemblies, four had a chromosome
    # between 39.9 and 57.8 Mbp and every one of them failed with exit 56,
    # "Sequence too long (max 32000000 permitted)".
    #
    # So anything over the window size is cut into overlapping windows FOR THE
    # PRODIGAL CALL ONLY, and `unchunk` puts the protein coordinates back into
    # ${prefix}.screen.fa space afterwards.  Nothing downstream sees a window:
    # that matters because the locus_id carries the parent sequence id, and
    # drop_self_alignments() discards an assembly-arm candidate's hit to its
    # own position by matching the PAF target against that id.  Loci named
    # after windows would therefore make every assembly-arm candidate look
    # integrated.
    #
    # Reads are far shorter than the window, so the read arm skips both steps
    # and prodigal reads screen.fa directly -- no extra pass over a read set.
    MAXSEQ=\$(seqkit fx2tab --name --only-id --length ${prefix}.screen.fa \\
        | awk -F'\\t' 'BEGIN {m = 0} {if (\$2 > m) m = \$2} END {print m + 0}')

    PRODIGAL_IN=${prefix}.screen.fa
    CHUNKED=no
    if [ "\$MAXSEQ" -gt ${params.prodigal_window_bp} ]; then
        candidate_loci.py chunk \\
            --fasta ${prefix}.screen.fa \\
            --window ${params.prodigal_window_bp} \\
            --overlap ${params.prodigal_window_overlap_bp} \\
            --out ${prefix}.chunks.fa
        PRODIGAL_IN=${prefix}.chunks.fa
        CHUNKED=yes
    fi

    prodigal \\
        -p meta \\
        -m \\
        -q \\
        -i "\$PRODIGAL_IN" \\
        -a ${prefix}.raw.faa \\
        -d ${prefix}.genes.fna \\
        -f gff \\
        -o ${prefix}.raw.gff

    if [ "\$CHUNKED" = yes ]; then
        candidate_loci.py unchunk \\
            --proteins ${prefix}.raw.faa \\
            --gff ${prefix}.raw.gff \\
            --out-proteins ${prefix}.proteins.faa \\
            --out-gff ${prefix}.genes.gff
        rm -f ${prefix}.chunks.fa
    else
        mv ${prefix}.raw.faa ${prefix}.proteins.faa
        mv ${prefix}.raw.gff ${prefix}.genes.gff
    fi

    rm -f ${prefix}.raw.faa ${prefix}.raw.gff ${prefix}.genes.fna
    """
}
