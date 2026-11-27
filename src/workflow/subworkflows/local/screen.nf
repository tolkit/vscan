/*
 * SCREEN -- the shared core: hallmark search, specificity gate, evidence
 * channels, classification.  Both arms run this; they differ only in what
 * they hand it (see assembly_arm.nf and read_arm.nf).
 *
 * The channel structure is the design.  Each evidence channel is produced
 * independently and joined back on meta at the end, and a channel that could
 * not be produced for a sample is replaced by the assets/no_file.txt
 * placeholder, which BUILD_EVIDENCE turns into an omitted flag and the Python
 * package turns into an empty cell.  An empty cell means "never measured" and
 * is distinct from a measured negative -- `no_flank` versus no flank channel
 * at all -- which is why no process here ever emits a plausible-looking empty
 * result in place of a missing one.
 */

include { TRANSLATE           } from '../../modules/local/translate.nf'
include { HMMSEARCH_PROFILES  } from '../../modules/local/hmmsearch_profiles.nf'
include { HMMSEARCH_DECOYS    } from '../../modules/local/hmmsearch_decoys.nf'
include { EXTRACT_CANDIDATES  } from '../../modules/local/extract_candidates.nf'
include { MAP_TO_HOST         } from '../../modules/local/map_to_host.nf'
include { SELF_ALIGN          } from '../../modules/local/self_align.nf'
include { LOCUS_COVERAGE      } from '../../modules/local/locus_coverage.nf'
include { ORF_INTEGRITY       } from '../../modules/local/orf_integrity.nf'
include { INVERTED_REPEATS    } from '../../modules/local/inverted_repeats.nf'
include { METHYLATION         } from '../../modules/local/methylation.nf'
include { BUILD_EVIDENCE      } from '../../modules/local/build_evidence.nf'
include { CLASSIFY            } from '../../modules/local/classify.nf'
include { RECOVER_GENOME      } from '../../modules/local/recover_genome.nf'

workflow SCREEN {
    take:
    ch_samples           // [ meta, files ]  files = [screen, assembly, reads, bam, genotype, srna]
    ch_profiles_i        // value channel: path
    ch_profiles_ii       // value channel: path
    ch_profiles_vii      // value channel: path
    ch_decoys            // value channel: path
    ch_reference_unit    // value channel: path or no_file.txt
    ch_reference_proteins// value channel: path or no_file.txt

    main:
    def no_file = file("${projectDir}/assets/no_file.txt")

    // ------------------------------------------------------------ 1. ORFs
    TRANSLATE(ch_samples.map { meta, files -> tuple(meta, files.screen) })

    // --------------------------------------------- 2./3. hallmarks and decoys
    HMMSEARCH_PROFILES(TRANSLATE.out.proteins, ch_profiles_i, ch_profiles_ii, ch_profiles_vii)
    HMMSEARCH_DECOYS(TRANSLATE.out.proteins, ch_decoys)

    // ------------------------------------------------------ candidate loci
    // The decoy table is joined in here, not just at BUILD_EVIDENCE, so the
    // specificity gate runs BEFORE the expensive structural channels.  Every
    // one of those runs per locus, and on the five-species pilot 94-99.8% of
    // loci could not clear the margin: SELF_ALIGN was doing all-vs-all
    // minimap2 over tens to hundreds of megabases of sequence that was going
    // to be rejected, and blew a four-hour wall clock doing it.
    EXTRACT_CANDIDATES(
        TRANSLATE.out.proteins
            .join(TRANSLATE.out.fasta)
            .join(HMMSEARCH_PROFILES.out.hits)
            .join(HMMSEARCH_PROFILES.out.classes)
            .join(HMMSEARCH_DECOYS.out.decoys)
    )

    ch_candidates = EXTRACT_CANDIDATES.out.fasta

    // ------------------------------------------------- 4. host flanks (PAF)
    MAP_TO_HOST(
        ch_candidates.join(ch_samples.map { meta, files -> tuple(meta, files.assembly) })
    )

    // ------------------------------------------------ 5. circularity (PAF)
    // Read arm only, and this is a scientific restriction rather than a
    // technical one: a curated assembly has already collapsed tandem copies
    // of a unit into one, so a self-alignment of assembled sequence cannot
    // show the head-to-tail concatemer that identifies a rolling-circle
    // episome.  Leaving the channel unmeasured in the assembly arm is
    // correct; emitting 'linear' there would be a false negative.
    SELF_ALIGN(
        ch_candidates.filter { meta, _fa -> meta.arm == 'read' },
        ch_reference_unit
    )

    // -------------------------------------------------------- 6. coverage
    // Needs reads.  Always available in the read arm; in the assembly arm
    // only when the samplesheet supplies a reads path.
    ch_coverage_in = ch_samples
        .map { meta, files -> tuple(meta, files.reads, files.assembly) }
        .filter { _meta, reads, _asm -> reads.name != 'no_file.txt' }
        .join(EXTRACT_CANDIDATES.out.bed)
    LOCUS_COVERAGE(ch_coverage_in)

    // --------------------------------------------------- 7. ORF integrity
    // Needs a reference protein set to align against; without
    // params.reference_proteins the channel stays unmeasured.
    ch_orf_in = params.reference_proteins
        ? ch_candidates.join(EXTRACT_CANDIDATES.out.table)
        : channel.empty()
    ORF_INTEGRITY(ch_orf_in, ch_reference_proteins)

    // ------------------------------------------------- 8. inverted repeats
    // GATED: einverted is not installed here (see the module file).
    ch_ir_in = params.run_inverted_repeats
        ? TRANSLATE.out.fasta.join(EXTRACT_CANDIDATES.out.flanks_bed)
        : channel.empty()
    INVERTED_REPEATS(ch_ir_in)

    // ----------------------------------------------------- 9. methylation
    // GATED: pb-CpG-tools is not installed here, and the MM/ML tags may not
    // survive deposition (see the module file).  Needs a samplesheet bam.
    ch_methyl_in = params.run_methylation
        ? ch_samples
            .map { meta, files -> tuple(meta, files.bam, files.assembly) }
            .filter { _meta, bam, _asm -> bam.name != 'no_file.txt' }
            .join(EXTRACT_CANDIDATES.out.bed)
        : channel.empty()
    METHYLATION(ch_methyl_in)

    // ------------------------------- channels supplied as files, not computed
    ch_genotype = ch_samples.map { meta, files -> tuple(meta, files.genotype) }
    ch_srna     = ch_samples.map { meta, files -> tuple(meta, files.srna) }

    // ------------------------------------------------- 10. join everything
    // Built up left to right in exactly the order BUILD_EVIDENCE declares its
    // inputs.  add_optional() keeps samples that lack a channel, substituting
    // the placeholder, rather than dropping them from the survey.
    ch_evidence = HMMSEARCH_PROFILES.out.hits
    // loci.tsv is joined, not add_optional'd: it defines locus identity, and
    // every per-locus table downstream is keyed on the ids it hands out, so a
    // sample without it has nothing to join on and must not reach the process.
    ch_evidence = ch_evidence.join(EXTRACT_CANDIDATES.out.table)
    // ORF coordinates, also joined rather than optional.  The decoy margin is
    // the hallmark's score minus the best decoy ON THE SAME ORF, so without
    // positions no decoy hit can be attributed to one ORF and the comparison
    // degrades to the best decoy anywhere on the parent sequence.  On a plant
    // chromosome that is always a strong Ty3/gypsy RT, which rejects every
    // candidate: the pilot measured 0 survivors in all five species before
    // this was wired through.
    ch_evidence = ch_evidence.join(TRANSLATE.out.proteins)
    ch_evidence = add_optional(ch_evidence, HMMSEARCH_PROFILES.out.classes, no_file)
    ch_evidence = add_optional(ch_evidence, HMMSEARCH_DECOYS.out.decoys,   no_file)
    ch_evidence = add_optional(ch_evidence, MAP_TO_HOST.out.paf,           no_file)
    ch_evidence = add_optional(ch_evidence, SELF_ALIGN.out.paf,            no_file)
    ch_evidence = add_optional(ch_evidence, LOCUS_COVERAGE.out.depth,      no_file)
    ch_evidence = add_optional(ch_evidence, LOCUS_COVERAGE.out.median,     no_file)
    ch_evidence = add_optional(ch_evidence, ORF_INTEGRITY.out.orfs,        no_file)
    ch_evidence = add_optional(ch_evidence, INVERTED_REPEATS.out.repeats,  no_file)
    ch_evidence = add_optional(ch_evidence, METHYLATION.out.methyl,        no_file)
    ch_evidence = add_optional(ch_evidence, ch_genotype,                   no_file)
    ch_evidence = add_optional(ch_evidence, ch_srna,                       no_file)

    BUILD_EVIDENCE(ch_evidence)

    // ---------------------------------------------------- 11. classify
    CLASSIFY(BUILD_EVIDENCE.out.candidates)

    // ------------------------------------------- 12. recover whole genomes
    // Where a read carries tandem copies of one unit, those copies are a
    // complete circular genome several times over. Selection happens inside
    // the process on the measured circularity channel, so a sample with no
    // circular locus simply produces no genomes rather than being filtered
    // out here and losing its metrics row.
    ch_recover = BUILD_EVIDENCE.out.candidates
        .join(EXTRACT_CANDIDATES.out.fasta)
        .join(CLASSIFY.out.calls)
    ch_recover = add_optional(ch_recover, SELF_ALIGN.out.paf, no_file)
    RECOVER_GENOME(ch_recover)

    emit:
    candidates = BUILD_EVIDENCE.out.candidates
    calls      = CLASSIFY.out.calls
    rejected   = CLASSIFY.out.rejected
    summary    = CLASSIFY.out.summary
    loci       = EXTRACT_CANDIDATES.out.table
    screened   = TRANSLATE.out.fasta
    genomes    = RECOVER_GENOME.out.genomes
    genome_metrics = RECOVER_GENOME.out.metrics
}

/*
 * Left-join an optional per-sample channel onto an accumulating tuple,
 * substituting `placeholder` where the right-hand channel has nothing for
 * that sample.
 *
 * `remainder: true` is what keeps the sample: a plain join would drop any
 * sample for which the optional channel is empty, which would quietly shrink
 * the survey every time a channel was unobtainable.
 */
def add_optional(accumulated, extra, placeholder) {
    return accumulated
        .join(extra, remainder: true)
        .filter { row -> row[1] != null }            // drop right-only rows
        .map { row -> [row[0]] + row[1..-1].collect { slot -> slot == null ? placeholder : slot } }
}
