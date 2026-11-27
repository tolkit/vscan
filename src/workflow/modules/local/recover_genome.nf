/*
 * RECOVER_GENOME -- turn concatemeric reads into complete circular genomes.
 *
 * Rolling-circle replication puts head-to-tail copies of a small circular
 * genome into one molecule, so a HiFi read across such a product carries the
 * genome several times over.  A 2-3 kb CRESS virus fits into a 20 kb read
 * five or six times; a 7-8 kb pararetrovirus fits twice.  Those copies are
 * independent syntheses sequenced independently, so a consensus over them
 * averages out sequencing error and yields a genome good enough to deposit.
 *
 * Three steps, kept in one process on purpose.  Each locus needs its own
 * small alignment, and a sample can have tens of them; making each a separate
 * Nextflow task would spawn thousands of sub-second jobs and thousands of
 * work directories, which this filesystem's file-count quota will not thank
 * us for.  The loop below is cheap and stays inside one task directory.
 *
 *   1. `recover copies`    cut each concatemer at its repeat period
 *   2. mafft               align the copies, so an indel in one copy shifts
 *                          an alignment column rather than every downstream
 *                          base of that copy
 *   3. `recover consensus` majority per column, then rotate to a defined
 *                          start so the same circle always spells the same
 *
 * What this does NOT do: class I viruses (100 kb and up) do not fit inside a
 * read, so nothing here recovers them and the process will simply find no
 * eligible loci.  Those need assembly over the candidate reads -- hifiasm on
 * the subset -- which is a different job and not attempted here.
 *
 * Scope note: selection is on the measured `circularity` channel, not on the
 * final call, so an INTEGRATED element that is releasing circles -- the
 * reactivatable case -- is recovered too.  That is deliberate: it is the most
 * interesting genome in the dataset.  The call travels into the FASTA header
 * and the metrics table, so a released genome is never mistaken for a free
 * one that was never integrated.
 */
process RECOVER_GENOME {
    tag "${meta.id}"

    publishDir "${params.outdir}/${meta.id}/genomes", mode: params.publish_mode

    // Resources: ESTIMATE.  Each alignment is a handful of sequences of at
    // most ~10 kb, which mafft does in well under a second; the work is
    // dominated by the number of loci, not the size of any one.  4 GB is
    // generous for a sample with a few hundred circular loci.
    cpus   4
    memory { 4.GB * task.attempt }
    time   { 4.h * task.attempt }

    input:
    tuple val(meta),
          path(candidates),
          path(candidate_fasta),
          path(calls),
          path(self_paf, stageAs: 'in_self/*')

    output:
    tuple val(meta), path("${meta.id}.genomes.fa"),  emit: genomes,  optional: true
    tuple val(meta), path("${meta.id}.genomes.tsv"), emit: metrics
    path  "${meta.id}.recover.log",                  emit: log

    script:
    def prefix = meta.id
    // Last path segment, not `.name`: for a stageAs'd path `.name` keeps the
    // staging subdirectory, so a `.name` comparison never excludes the
    // placeholder.  See the longer note in build_evidence.nf.
    def present = { f -> f && "${f}".tokenize('/').last() != 'no_file.txt' }
    def self_arg = present.call(self_paf) ? "--self-align ${self_paf}" : ''
    // Rotating every genome to a motif is opt-in: the geminivirus origin
    // nonanucleotide is not the origin of every CRESS virus, and silently
    // rotating to a motif that is not this genome's origin would be worse
    // than an arbitrary but canonical start.
    def origin_arg = params.origin_motif ? "--origin-motif ${params.origin_motif}" : ''
    """
    set -euo pipefail
    export TMPDIR=/tmp

    mkdir -p copies aln

    PYTHONPATH=${params.classify_path}\${PYTHONPATH:+:\$PYTHONPATH} \\
    python3 -m vscan_classify.cli recover copies \\
        --candidates ${candidates} \\
        --candidate-fasta ${candidate_fasta} \\
        --calls ${calls} \\
        ${self_arg} \\
        --min-copies ${params.recover_min_copies} \\
        --min-copy-identity ${params.recover_min_copy_identity} \\
        --min-unit-bp ${params.recover_min_unit_bp} \\
        --max-unit-bp ${params.recover_max_unit_bp} \\
        --out-dir copies \\
        2> ${prefix}.recover.log

    # Align each locus's copies. A locus with a single copy has nothing to
    # align, so it is copied through unchanged and the consensus step records
    # that it carries the read's own error rate.
    shopt -s nullglob
    for f in copies/*.copies.fa; do
        base=\$(basename "\$f")
        n=\$(grep -c '^>' "\$f" || true)
        if [ "\$n" -ge 2 ]; then
            mafft --auto --quiet --thread ${task.cpus} "\$f" > "aln/\$base"
        else
            cp "\$f" "aln/\$base"
        fi
    done

    PYTHONPATH=${params.classify_path}\${PYTHONPATH:+:\$PYTHONPATH} \\
    python3 -m vscan_classify.cli recover consensus \\
        --alignments aln \\
        --index copies/index.tsv \\
        ${origin_arg} \\
        --out-fasta ${prefix}.genomes.fa \\
        --out-table ${prefix}.genomes.tsv \\
        >> ${prefix}.recover.log 2>&1

    # An empty FASTA is not a result: drop it so downstream sees nothing
    # rather than an empty file that looks like a measured absence.
    if [ ! -s ${prefix}.genomes.fa ]; then
        rm -f ${prefix}.genomes.fa
    fi
    """
}
