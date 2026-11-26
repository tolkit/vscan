/*
 * ORF_INTEGRITY -- frameshifts and premature stops per candidate unit.
 *
 * This is the channel that separates a dead fossil from something that could
 * still be expressed.  A pararetroviral or large dsDNA ORF that has
 * accumulated frameshifts and internal stop codons cannot produce protein; an
 * intact ORF set is a precondition for "reactivatable".
 *
 * Method: tblastn the reference viral proteins against the candidate loci
 * (not the other way round) so that each reference protein's alignment to the
 * locus is visible in full.  Three things are then read off it:
 *
 *   frameshifts      the same reference protein aligning to one locus in more
 *                    than one subject frame on the same strand
 *   premature stops  '*' characters inside the translated subject alignment,
 *                    which is why `sseq` is in the output format
 *   orf_coverage     the fraction of the reference protein covered by
 *                    non-overlapping HSPs
 *
 * `-seg no` because viral structural proteins are compositionally biased and
 * SEG filtering removes real alignment; `-db_gencode 1` because these are
 * eukaryotic viruses, not bacteria.
 */
process ORF_INTEGRITY {
    tag "${meta.id}"

    publishDir "${params.outdir}/${meta.id}/orfs", mode: params.publish_mode

    // Resources: ESTIMATE.  tblastn of a few hundred reference proteins
    // against a candidate set of at most a few megabases: minutes, not hours.
    // 4 cores because BLAST's threading over a small database saturates
    // early; memory is the database plus one HSP table.
    cpus   4
    memory { 8.GB * task.attempt }
    time   { 4.h * task.attempt }

    input:
    tuple val(meta), path(candidates), path(loci_table)
    path reference_proteins

    output:
    tuple val(meta), path("${meta.id}.orfs.tsv"), emit: orfs
    path "${meta.id}.tblastn.tsv"

    script:
    def prefix = meta.id
    """
    set -euo pipefail

    makeblastdb \\
        -in ${candidates} \\
        -dbtype nucl \\
        -out ${prefix}_candidates \\
        -title ${prefix}_candidates

    tblastn \\
        -query ${reference_proteins} \\
        -db ${prefix}_candidates \\
        -db_gencode 1 \\
        -seg no \\
        -evalue 1e-5 \\
        -max_target_seqs 5000 \\
        -num_threads ${task.cpus} \\
        -outfmt '6 qseqid sseqid pident length qstart qend sstart send sframe evalue bitscore qlen slen sseq' \\
        -out ${prefix}.tblastn.tsv

    orf_integrity.py \\
        --tblastn ${prefix}.tblastn.tsv \\
        --loci ${loci_table} \\
        --out ${prefix}.orfs.tsv
    """
}
