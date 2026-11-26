/*
 * INVERTED_REPEATS -- annotate inverted repeats in the sequence flanking the
 * viral segment.
 *
 * Why it is an evidence channel: terminal inverted repeats either side of a
 * viral-looking segment are the signature of a transposable element that has
 * captured viral genes rather than of a virus that integrated -- Polinton and
 * helitron-derived material is exactly what the decoy library is built
 * against, and an IR pair at the boundary is independent corroboration of the
 * same suspicion.
 *
 *  ##  GATED OFF: params.run_inverted_repeats, default false.  ##
 *
 * EMBOSS einverted is NOT available as an environment module on this farm
 * (checked against `module -t avail`).  The call below is the real
 * invocation, written out so it can be reviewed and so that turning the gate
 * on is the only change needed once the tool exists.  To enable it, one of:
 *
 *   - install EMBOSS as a module (einverted is in the EMBOSS 6.6.0 suite) and
 *     add it to the withName: 'INVERTED_REPEATS' module directive in
 *     conf/farm.config, then run with --run_inverted_repeats;
 *   - or substitute a tool that is installable here and change the parser:
 *     `blastn -query flanks.fa -subject flanks.fa -strand minus` finds the
 *     same structures from the blast module that is already available, at the
 *     cost of einverted's gap model.
 *
 * einverted parameters: the defaults are tuned for small hairpins.  -gap 12
 * -threshold 50 -match 3 -mismatch -4 is the usual starting point for
 * element-scale terminal repeats; -maxrepeat bounds the separation of the two
 * arms to the flank window so an IR pair spanning the whole locus is still
 * found.
 */
process INVERTED_REPEATS {
    tag "${meta.id}"

    publishDir "${params.outdir}/${meta.id}/repeats", mode: params.publish_mode

    // Resources: ESTIMATE, and necessarily a loose one since the tool has
    // never been run here.  einverted is single threaded and quadratic in
    // sequence length, which is why it is given the flanks rather than the
    // whole locus; at 2 x 20 kb per locus this is minutes per sample.
    cpus   1
    memory { 4.GB * task.attempt }
    time   { 4.h * task.attempt }

    input:
    tuple val(meta), path(screen_fasta), path(flanks_bed)

    output:
    tuple val(meta), path("${meta.id}.repeats.tsv"), emit: repeats
    path "${meta.id}.einverted.inv", optional: true

    script:
    def prefix = meta.id
    """
    set -euo pipefail

    # The flanks, not the whole locus: two intervals per locus, named
    # <locus_id>:left and <locus_id>:right by candidate_loci.py.
    seqkit subseq --bed ${flanks_bed} ${screen_fasta} > ${prefix}.flanks.fa

    einverted \\
        -sequence ${prefix}.flanks.fa \\
        -gap 12 \\
        -threshold 50 \\
        -match 3 \\
        -mismatch -4 \\
        -maxrepeat ${params.flank_bp} \\
        -outfile ${prefix}.einverted.inv \\
        -outseq ${prefix}.einverted.fa

    # einverted writes one block per repeat pair, headed by a line of the form
    #   <seqname>: Score 30: 17/20 ( 85%) matches, 1 gaps
    # Those header lines carry everything the evidence step needs; the
    # alignment blocks below them are for human reading.  Aggregated per
    # locus, with the left/right suffix stripped, so one row per locus:
    # present/absent is a threshold the Python side applies, not one baked in
    # here.
    awk -v OFS='\\t' '
        /Score [0-9]+:/ {
            name = \$1; sub(/:\$/, "", name);
            sub(/:(left|right)\$/, "", name);
            score = \$3; sub(/:\$/, "", score);
            n[name]++;
            if (score + 0 > best[name] + 0) { best[name] = score; arms[name] = \$4 }
            gaps[name] += \$8;
        }
        END {
            print "locus_id", "ir_count", "ir_best_score", "ir_best_arms", "ir_gaps";
            for (k in n) print k, n[k], best[k], arms[k], gaps[k];
        }
    ' ${prefix}.einverted.inv > ${prefix}.repeats.tsv
    """
}
