/*
 * METHYLATION -- 5mC fraction per candidate locus from HiFi base
 * modification calls.
 *
 * Why it is an evidence channel: a heavily CpG-methylated integrated element
 * is epigenetically silenced, which is the "dead or dormant" end of the
 * activity axis; an unmethylated copy of the same element is the
 * reactivatable case; an episome replicating in the tissue is typically
 * unmethylated.  Read-level 5mC is the only channel here that speaks to
 * silencing directly rather than by inference.
 *
 *  ##  GATED OFF: params.run_methylation, default false.  ##
 *
 * Two separate reasons it is off:
 *
 * 1. pb-CpG-tools is NOT available as an environment module on this farm.
 *    The `aligned_bam_to_cpg_scores` call below is written out in full; the
 *    flag names follow pb-CpG-tools v2 and MUST be checked against whichever
 *    release gets installed (v1 took a different interface entirely).  To
 *    enable: install pb-CpG-tools (a static Rust binary plus its model
 *    files), add it to PATH for this process -- via a module directive in
 *    conf/farm.config, or params-supplied absolute path -- and set
 *    --run_methylation.
 *
 * 2. OPEN QUESTION, to settle in week one, before any of this is worth
 *    installing: do the deposited Darwin Tree of Life HiFi data retain their
 *    MM and ML tags, or were the reads converted to FASTQ before deposition?
 *    The tags are what carry the per-read 5mC calls.  If they were dropped at
 *    deposition then this channel is simply unobtainable from public data for
 *    the published genomes, and the methylation axis can only be exercised on
 *    samples where the group holds the original unaligned BAM.  Check by
 *    pulling one deposited HiFi BAM and running
 *        samtools view <bam> | head -n 1000 | grep -c -E 'MM:Z|ML:B'
 *    and record the answer in the project hub rather than in this comment.
 *
 * The BAM also has to be ALIGNED and carry the tags: the samplesheet `bam`
 * column is where it comes from, and samples without one are skipped by the
 * subworkflow rather than re-mapped, because re-mapping a FASTQ cannot put
 * back tags that the FASTQ never had.
 */
process METHYLATION {
    tag "${meta.id}"

    publishDir "${params.outdir}/${meta.id}/methylation", mode: params.publish_mode

    // Resources: ESTIMATE, and loose -- the tool has not been run here.
    // pb-CpG-tools pileups a whole aligned HiFi BAM; 8 threads and 16 GB is
    // the order of magnitude reported for plant-sized references, and the
    // trace will correct it on the first real run.
    cpus   8
    memory { 16.GB * task.attempt }
    time   { 8.h * task.attempt }

    input:
    tuple val(meta), path(bam), path(host_assembly), path(loci_bed)

    output:
    tuple val(meta), path("${meta.id}.cpg.bed"), emit: methyl

    script:
    def prefix = meta.id
    """
    set -euo pipefail

    # Guard rather than fail silently: if the tags are not there, the output
    # would be an empty-but-valid BED, which `evidence` cannot distinguish
    # from "no methylation at this locus".  An empty channel (no file) means
    # "not measured"; a BED of zeros would mean "measured as unmethylated".
    if ! samtools view ${bam} | head -n 2000 | grep -q -E 'MM:Z|ML:B'; then
        echo "ERROR: ${bam} carries no MM/ML base modification tags in its first 2000 records." >&2
        echo "       The methylation channel cannot be built from this file; see the comment" >&2
        echo "       in modules/local/methylation.nf about DToL deposition." >&2
        exit 1
    fi

    # The samplesheet gives an aligned BAM but not its index; index it here
    # rather than requiring the index to sit next to the deposited file.
    # CSI, because plant chromosomes exceed the 512 Mbp limit of BAI.
    samtools index -c -@ ${task.cpus} ${bam}

    aligned_bam_to_cpg_scores \\
        --bam ${bam} \\
        --ref ${host_assembly} \\
        --output-prefix ${prefix} \\
        --modsites-mode reference \\
        --pileup-mode model \\
        --threads ${task.cpus}

    # Restrict the genome-wide pileup to the candidate loci.  Same columns,
    # so what `evidence --methyl` receives is still pb-CpG-tools output.
    bedtools intersect \\
        -a ${prefix}.combined.bed \\
        -b ${loci_bed} \\
        -u \\
        > ${prefix}.cpg.bed
    """
}
