/*
 * BUILD_EVIDENCE -- join every channel into candidates.tsv.
 *
 * `loci.tsv` is passed in and is REQUIRED: it is what defines a candidate
 * locus and its id, and every per-locus table here is keyed on that id.
 * Passing it means the definition lives in one place (EXTRACT_CANDIDATES)
 * instead of being re-derived here and silently disagreeing.  It also
 * lets `evidence` discount a window's alignment to its own source
 * position, which the assembly arm produces for every candidate.
 *
 * `vscan_classify.cli evidence` owns the join and the state assignment: each
 * raw input file becomes one of the eight evidence channels, and a channel
 * with no input file becomes an empty cell.  That distinction is load
 * bearing, so the workflow must never substitute an empty file for a missing
 * one: `no_flank` means we looked and found no host flank, an empty cell
 * means we never looked.  Hence the optional-argument handling below -- a
 * channel that was not produced for this sample has its flag omitted
 * entirely.
 *
 * --hits and --out are the only required inputs.  Everything else is
 * optional, which is what lets the assembly arm run with a small subset of
 * the channels and the read arm with all of them.
 */
process BUILD_EVIDENCE {
    tag "${meta.id}"

    publishDir "${params.outdir}/${meta.id}/evidence", mode: params.publish_mode

    // Resources: ESTIMATE.  Pure table joining in Python over, at most, the
    // domtblout and PAF files for one sample; seconds to minutes.  4 GB is a
    // guard against a pathological read set producing a very large PAF.
    cpus   1
    memory { 4.GB * task.attempt }
    time   { 2.h * task.attempt }

    // Every optional slot is staged into its own subdirectory.  The absent
    // ones all arrive as the same assets/no_file.txt placeholder, and without
    // stageAs they would collide on that one basename.
    input:
    tuple val(meta),
          path(hits),
          path(loci),
          path(proteins),
          path(classes,     stageAs: 'in_classes/*'),
          path(decoys,      stageAs: 'in_decoys/*'),
          path(flanks,      stageAs: 'in_flanks/*'),
          path(self_paf,    stageAs: 'in_self/*'),
          path(depth,       stageAs: 'in_depth/*'),
          path(host_median, stageAs: 'in_median/*'),
          path(orfs,        stageAs: 'in_orfs/*'),
          path(repeats,     stageAs: 'in_repeats/*'),
          path(methyl,      stageAs: 'in_methyl/*'),
          path(genotype,    stageAs: 'in_genotype/*'),
          path(srna,        stageAs: 'in_srna/*')

    output:
    tuple val(meta), path("${meta.id}.candidates.tsv"), emit: candidates

    script:
    def prefix = meta.id
    // Take the last path segment, not `.name`.  For a path staged with a
    // subdirectory pattern, `.name` returns the staged path INCLUDING that
    // directory -- "in_self/no_file.txt", not "no_file.txt" -- so comparing it
    // against the bare placeholder name never matched and every absent
    // optional input was passed to the classifier, which then tried to parse
    // the placeholder text as PAF.  The stageAs above is what makes `.name`
    // behave this way, so the collision fix is what broke the guard.
    def present = { f -> f && "${f}".tokenize('/').last() != 'no_file.txt' }
    def args = []
    if (present.call(classes))  args << "--profile-spec ${classes}"
    if (present.call(decoys))   args << "--decoys ${decoys}"
    if (present.call(flanks))   args << "--flanks ${flanks}"
    if (present.call(self_paf)) args << "--self-align ${self_paf}"
    if (present.call(depth))    args << "--depth ${depth}"
    if (present.call(orfs))     args << "--orfs ${orfs}"
    if (present.call(repeats))  args << "--repeats ${repeats}"
    if (present.call(methyl))   args << "--methyl ${methyl}"
    if (present.call(genotype)) args << "--genotype ${genotype}"
    if (present.call(srna))     args << "--srna ${srna}"
    def optional_args = args.join(' \\\n        ')
    // --host-median is a float, not a file: LOCUS_COVERAGE wrote it to a
    // one-line file so it could travel through a channel, and it is read back
    // here at the point of use.
    def median_arg = present.call(host_median) ? "--host-median \$(cat ${host_median})" : ''
    """
    set -euo pipefail

    PYTHONPATH=${params.classify_path}\${PYTHONPATH:+:\$PYTHONPATH} \\
    python3 -m vscan_classify.cli evidence \\
        --hits ${hits} \\
        --loci ${loci} \\
        --orf-faa ${proteins} \\
        ${optional_args} \\
        ${median_arg} \\
        --sample-id ${meta.id} \\
        --species '${meta.species}' \\
        --taxid '${meta.taxid}' \\
        --assembly-accession '${meta.assembly_accession ?: ""}' \\
        --arm ${meta.arm} \\
        --min-tandem-span-fraction ${params.min_tandem_span_fraction} \\
        --out ${prefix}.candidates.tsv
    """
}
