/*
 * LOCUS_COVERAGE -- depth at the candidate loci, and the host genome median
 * to compare it against.
 *
 * The coverage channel asks whether the locus is replicating independently of
 * the chromosome it sits near.  A single integrated copy reads at the host's
 * own depth; an episome amplified in the sequenced tissue reads far above it;
 * a locus well below host depth in a read set is a minority template, perhaps
 * somatic.  The ratio is only interpretable against a genome-wide median, so
 * this process emits both numbers and `evidence` is handed both.
 *
 * The reads mapped here are the sample's own HiFi reads, mapped to the host
 * assembly -- not to the candidates -- so that the locus depth and the host
 * median come off one alignment and one mapping-quality threshold.
 */
process LOCUS_COVERAGE {
    tag "${meta.id}"

    publishDir "${params.outdir}/${meta.id}/coverage", mode: params.publish_mode, pattern: "*.{tsv,txt}"

    // Resources: ESTIMATE, and this is the expensive process of the pipeline.
    // minimap2 of a full HiFi read set (~30-60 Gbp for a plant at 20-30x)
    // against a multi-Gbp assembly: memory is the index (~1 GB per 100 Mbp,
    // so ~30 GB at 3 Gbp) plus samtools sort buffers, hence 64 GB; 16 cores
    // because this is the one step where the mapping, not the index build,
    // dominates.  Calibrate both from peak_rss and realtime in the trace
    // before running the full survey -- this figure sets the core-hour total.
    cpus   16
    memory { 64.GB * task.attempt }
    time   { 24.h * task.attempt }

    input:
    tuple val(meta), path(reads), path(host_assembly), path(loci_bed)

    output:
    tuple val(meta), path("${meta.id}.depth.tsv"),       emit: depth
    tuple val(meta), path("${meta.id}.host_median.txt"), emit: median
    tuple val(meta), path("${meta.id}.host.bam"), path("${meta.id}.host.bam.csi"), emit: bam
    path "${meta.id}.coverage_summary.tsv"

    script:
    def prefix     = meta.id
    def sort_cpus  = Math.max(1, (task.cpus as int).intdiv(4))
    def map_cpus   = Math.max(1, (task.cpus as int) - sort_cpus)
    """
    set -euo pipefail

    # Node-local scratch for the sort: TMPDIR is set to /tmp in
    # nextflow.config and must not be a Lustre path.
    minimap2 \\
        -t ${map_cpus} \\
        -ax map-hifi \\
        -I ${params.minimap2_index_size} \\
        --MD \\
        -R '@RG\\tID:${prefix}\\tSM:${prefix}\\tPL:PACBIO' \\
        ${host_assembly} \\
        ${reads} \\
        | samtools sort \\
            -@ ${sort_cpus} \\
            -T \${TMPDIR}/${prefix}.sort \\
            -o ${prefix}.host.bam

    # CSI rather than BAI: plant chromosomes routinely exceed the 512 Mbp
    # limit of the BAI index format.
    samtools index -c -@ ${task.cpus} ${prefix}.host.bam

    # Per-locus depth at every base of every candidate window.
    # -a reports zero-depth bases too, which is the difference between "no
    # coverage here" and "this base was not examined".
    # -Q 1 drops multi-mapping reads with MAPQ 0, which otherwise inflate
    # depth over repetitive flanks; -q 0 keeps all bases, HiFi QVs are high.
    samtools depth \\
        -a \\
        -q 0 \\
        -Q 1 \\
        -b ${loci_bed} \\
        ${prefix}.host.bam \\
        > ${prefix}.depth.tsv

    # Host genome median depth.  Every base of a multi-Gbp genome through
    # sort(1) is not worth the IO, so sample every params.depth_stride-th
    # base: at the default 1000 a 3 Gbp genome gives 3M values, which is an
    # exact median of a 0.1% systematic sample and far more precision than the
    # host_like / decoupled distinction needs.
    samtools depth -a -q 0 -Q 1 ${prefix}.host.bam \\
        | awk -v stride=${params.depth_stride} 'NR % stride == 0 { print \$3 }' \\
        | sort -n -S 1G -T \${TMPDIR} \\
        | awk '{ d[NR] = \$1 }
               END {
                   if (NR == 0) { print "NA"; exit 1 }
                   print (NR % 2 ? d[(NR + 1) / 2] : (d[NR / 2] + d[NR / 2 + 1]) / 2)
               }' \\
        > ${prefix}.host_median.txt

    # A small human-readable companion for the write-up; samtools coverage is
    # per-contig mean/breadth, which is the sanity check on the median above.
    samtools coverage ${prefix}.host.bam > ${prefix}.coverage_summary.tsv
    """
}
