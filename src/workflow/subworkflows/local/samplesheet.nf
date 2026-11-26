/*
 * SAMPLESHEET -- read and validate params.input, and split it by arm.
 *
 * Columns (see README.md for the full table; required ones first):
 *
 *   sample_id            required, unique.  Used as the prefix of every file
 *                        and as --sample-id to the Python package, so keep it
 *                        filename-safe: the ToL id (e.g. daAraThal1) is ideal.
 *   species              required.  Passed through as --species.
 *   taxid                required.  NCBI taxid; carried in the locus table.
 *   arm                  required, 'assembly' or 'read'.
 *   assembly             required.  Path to the host assembly FASTA.  In the
 *                        assembly arm it is also the sequence being screened;
 *                        in the read arm it is the mapping target for the
 *                        host-flank and coverage channels.
 *   reads                required for arm=read, optional for arm=assembly
 *                        (where, if given, it enables the coverage channel).
 *                        HiFi FASTQ or FASTA, gzipped or not.
 *   assembly_accession   optional.  Free text, for provenance in the tables.
 *   bam                  optional.  ALIGNED HiFi BAM retaining MM/ML base
 *                        modification tags; the only source for the
 *                        methylation channel.
 *   genotype             optional.  Presence/absence TSV across individuals,
 *                        produced outside this workflow.
 *   srna                 optional.  21-24 nt small RNA profile TSV per locus,
 *                        produced outside this workflow.
 *
 * Validation is deliberately strict and happens before any compute is
 * submitted: a missing file path in row 40 of the samplesheet should fail in
 * the first second, not after 39 genomes have been mapped.
 */

workflow SAMPLESHEET {
    take:
    samplesheet   // file: params.input

    main:
    def no_file = file("${projectDir}/assets/no_file.txt", checkIfExists: true)

    ch_rows = channel
        .fromPath(samplesheet, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { row -> validate_row(row, no_file) }

    // Reject duplicate sample ids: they would collide in publishDir and
    // silently overwrite each other's results.
    ch_rows
        .map { meta, _files -> meta.id }
        .toList()
        .map { ids ->
            def dups = ids.countBy { id -> id }.findAll { _k, v -> v > 1 }.keySet()
            if (dups) {
                error "Duplicate sample_id in ${samplesheet}: ${dups.join(', ')}"
            }
            if (ids.isEmpty()) {
                error "No rows in ${samplesheet}"
            }
            return ids.size()
        }

    ch_branched = ch_rows.branch { meta, _files ->
        assembly: meta.arm == 'assembly'
        read:     meta.arm == 'read'
    }

    emit:
    assembly = ch_branched.assembly
    read     = ch_branched.read
    all      = ch_rows
}

/*
 * One samplesheet row -> [ meta, files ].
 *
 * meta  : the small map that travels with every channel item and ends up in
 *         the process tag, the publish path and the Python package's
 *         --sample-id / --species / --arm arguments.
 * files : a map of resolved paths, with the assets/no_file.txt placeholder
 *         standing in for anything optional that was not supplied.  The
 *         placeholder is how a channel stays distinguishable from an empty
 *         result: BUILD_EVIDENCE omits the flag entirely for a placeholder,
 *         so the cell is empty ("never measured") rather than negative.
 */
def validate_row(row, no_file) {
    def required = ['sample_id', 'species', 'taxid', 'arm', 'assembly']
    required.each { key ->
        if (!row.containsKey(key)) {
            error "Samplesheet is missing the required column '${key}'. Columns found: ${row.keySet().join(', ')}"
        }
        if (!row[key]?.trim()) {
            error "Samplesheet row for '${row.sample_id ?: '<no sample_id>'}' has an empty required field '${key}'"
        }
    }

    def arm = row.arm.trim()
    if (!(arm in ['assembly', 'read'])) {
        error "Samplesheet row '${row.sample_id}': arm must be 'assembly' or 'read', not '${arm}'"
    }

    def meta = [
        id:        row.sample_id.trim(),
        species:   row.species.trim(),
        taxid:     row.taxid.trim(),
        arm:       arm,
        accession: (row.assembly_accession ?: '').trim()
    ]

    def resolve = { key, req ->
        def value = (row[key] ?: '').trim()
        if (!value) {
            if (req) {
                error "Samplesheet row '${meta.id}': column '${key}' is required for arm=${arm}"
            }
            return no_file
        }
        return file(value, checkIfExists: true)
    }

    def files = [
        assembly: resolve.call('assembly', true),
        reads:    resolve.call('reads', arm == 'read'),
        bam:      resolve.call('bam', false),
        genotype: resolve.call('genotype', false),
        srna:     resolve.call('srna', false)
    ]

    // The sequence actually screened for hallmarks: the assembly itself in
    // the assembly arm, the raw reads in the read arm.  That single
    // difference is the whole point of having two arms -- assembly curation
    // removes non-target sequence, so an episomal virus in the sequenced
    // tissue can be present in the reads and absent from the assembly.
    files.screen = arm == 'assembly' ? files.assembly : files.reads

    return [meta, files]
}
