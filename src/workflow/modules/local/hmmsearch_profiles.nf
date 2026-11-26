/*
 * HMMSEARCH_PROFILES -- hallmark search against the three Baltimore
 * sub-libraries (class I large dsDNA, class II ssDNA/CRESS, class VII
 * pararetroviruses).
 *
 * The sub-libraries are searched separately, not as one concatenated file,
 * for one reason: the Baltimore class of a hit has to be recoverable
 * downstream.  The three --domtblout tables are then concatenated into the
 * single `profiles.tbl` that `vscan_classify.cli evidence --hits` expects,
 * and a `profile_classes.tsv` side table records which library each profile
 * name came from (built with hmmstat, so it cannot drift from the libraries
 * actually searched).
 *
 * See README.md, "open interfaces": how `evidence` resolves a profile name to
 * a Baltimore class is the one thing this process cannot settle on its own.
 */
process HMMSEARCH_PROFILES {
    tag "${meta.id}"

    publishDir "${params.outdir}/${meta.id}/hmmsearch", mode: params.publish_mode

    // Resources: ESTIMATE.  hmmsearch scales with (library size x protein
    // residues) and parallelises well over --cpu.  8 cores is the point past
    // which the shared Lustre read of the protein file starts to dominate on
    // this farm.  Memory is dominated by the profile library held in RAM plus
    // per-thread DP matrices; 16 GB is generous for a few thousand profiles
    // and will show up as far lower peak_rss in the trace.
    cpus   8
    memory { 16.GB * task.attempt }
    time   { 24.h * task.attempt }

    input:
    tuple val(meta), path(proteins)
    path profiles_class_i
    path profiles_class_ii
    path profiles_class_vii

    output:
    tuple val(meta), path("${meta.id}.profiles.domtbl.tsv"),   emit: hits
    tuple val(meta), path("${meta.id}.profile_classes.tsv"),   emit: classes
    path "${meta.id}.class_*.domtbl.tsv",                      emit: per_class
    path "${meta.id}.hmmsearch.log"

    script:
    def prefix = meta.id
    """
    set -euo pipefail

    # One search per Baltimore class.  --domtblout is the per-domain table the
    # Python side parses; the human-readable output goes to the log.
    for pair in "I:${profiles_class_i}" "II:${profiles_class_ii}" "VII:${profiles_class_vii}"; do
        cls="\${pair%%:*}"
        lib="\${pair#*:}"

        hmmsearch \\
            --cpu ${task.cpus} \\
            -E ${params.hmm_evalue} \\
            --domE ${params.hmm_dom_evalue} \\
            --domtblout ${prefix}.class_\${cls}.domtbl.tsv \\
            "\${lib}" \\
            ${proteins} \\
            >> ${prefix}.hmmsearch.log

        # profile name -> Baltimore class, straight off the library itself
        hmmstat "\${lib}" \\
            | awk -v OFS='\\t' -v c="\${cls}" '!/^#/ && NF > 2 { print \$2, c }' \\
            >> ${prefix}.profile_classes.tmp
    done

    # Concatenated domtblout: the column header block from the first table,
    # then every data row from all three.  hmmsearch writes its trailing
    # provenance lines as comments too, so dropping '#' lines after the header
    # drops exactly those.
    grep '^#' ${prefix}.class_I.domtbl.tsv | head -n 3  > ${prefix}.profiles.domtbl.tsv
    grep -h -v '^#' ${prefix}.class_*.domtbl.tsv       >> ${prefix}.profiles.domtbl.tsv

    ( printf 'profile_id\\tbaltimore_class\\n'; sort -u ${prefix}.profile_classes.tmp ) \\
        > ${prefix}.profile_classes.tsv
    rm -f ${prefix}.profile_classes.tmp
    """
}
