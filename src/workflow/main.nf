#!/usr/bin/env nextflow
/*
 * vscan -- DNA-virus discovery pilot.
 *
 * Screens eukaryotic (mainly plant) genomes and PacBio HiFi reads for DNA
 * viruses in Baltimore classes I (large dsDNA), II (ssDNA / CRESS) and VII
 * (pararetroviruses), and for each viral sequence found in a plant genome
 * asks the question the survey literature does not: is it a dead fossil, a
 * reactivatable integrated element, or a live episomal infection?
 *
 * Two arms:
 *   assembly   screen published genome assemblies.  The control.
 *   read       screen raw HiFi reads.  The novel arm: assembly curation
 *              removes non-target sequence, so an episomal virus present in
 *              the sequenced tissue is often in the raw reads and absent from
 *              the published assembly.
 *
 * Usage (farm):
 *   module load nextflow/25.10.4-11177
 *   nextflow run src/workflow/main.nf -profile farm \
 *       -work-dir /lustre/scratch122/tol/teams/blaxter/<you>/vscan/work \
 *       --input samplesheet.csv \
 *       --profiles_class_i   data/hmm/class_i.hmm \
 *       --profiles_class_ii  data/hmm/class_ii.hmm \
 *       --profiles_class_vii data/hmm/class_vii.hmm \
 *       --decoy_library      data/hmm/decoys.hmm \
 *       --outdir results
 *
 * See README.md for the samplesheet columns, the gated-off processes and
 * where the runtime and memory figures come from.
 */

nextflow.enable.dsl = 2

include { SAMPLESHEET  } from './subworkflows/local/samplesheet.nf'
include { ASSEMBLY_ARM } from './subworkflows/local/assembly_arm.nf'
include { READ_ARM     } from './subworkflows/local/read_arm.nf'
include { BENCHMARKING } from './subworkflows/local/benchmarking.nf'
include { SPIKE_IN_LOD } from './subworkflows/local/spike_in_lod.nf'

def help_message() {
    log.info """
    vscan ${workflow.manifest.version}

    Required:
      --input                 samplesheet CSV (sample_id,species,taxid,arm,assembly,
                              reads,assembly_accession,bam,genotype,srna)
      --profiles_class_i      HMM library, Baltimore class I hallmarks
      --profiles_class_ii     HMM library, Baltimore class II hallmarks
      --profiles_class_vii    HMM library, Baltimore class VII hallmarks
      --decoy_library         HMM library of host mimics (LTR/Metaviridae RT,
                              helitron HUH endonuclease, Polinton capsid and
                              packaging genes)

    Commonly set:
      --outdir                results directory (default: ./results)
      --classify_path         path to the importable vscan_classify package
                              (default: <workflow>/../classify)
      --reference_proteins    reference viral proteins, enables the
                              ORF-integrity channel
      --min_margin            bit-score margin over the best decoy (default 10)
      --flank_bp              window kept either side of a hallmark hit
      --truth                 curated truth set TSV, enables the benchmark

    Gated off by default because the tool is not installed on this farm:
      --run_inverted_repeats      EMBOSS einverted
      --run_methylation           pb-CpG-tools
      --run_baseline_caulifinder  CAULIFINDER
      --run_baseline_genomad      geNomad  (also needs --genomad_db)
      --run_spike_in              pbsim3   (also needs --spike_virus, --pbsim_qshmm)

    Profiles: -profile farm | standard | test
    """.stripIndent()
}

workflow {
    if (params.help) {
        help_message()
        return
    }

    // Fail before submitting anything: a missing library path should cost a
    // second, not a queue slot.
    if (!params.input) {
        error "--input is required (samplesheet CSV). Run with --help."
    }
    ['profiles_class_i', 'profiles_class_ii', 'profiles_class_vii', 'decoy_library'].each { key ->
        if (!params[key]) {
            error "--${key} is required: the hallmark search and its decoy gate are not optional. Run with --help."
        }
    }

    def no_file = file("${projectDir}/assets/no_file.txt", checkIfExists: true)

    ch_profiles_i         = channel.value(file(params.profiles_class_i,   checkIfExists: true))
    ch_profiles_ii        = channel.value(file(params.profiles_class_ii,  checkIfExists: true))
    ch_profiles_vii       = channel.value(file(params.profiles_class_vii, checkIfExists: true))
    ch_decoys             = channel.value(file(params.decoy_library,      checkIfExists: true))
    ch_reference_unit     = channel.value(params.self_align_reference
                                ? file(params.self_align_reference, checkIfExists: true)
                                : no_file)
    ch_reference_proteins = channel.value(params.reference_proteins
                                ? file(params.reference_proteins, checkIfExists: true)
                                : no_file)

    // ------------------------------------------------------------- input
    SAMPLESHEET(file(params.input, checkIfExists: true))

    // ------------------------------------------------------------- arms
    ASSEMBLY_ARM(
        SAMPLESHEET.out.assembly,
        ch_profiles_i, ch_profiles_ii, ch_profiles_vii, ch_decoys,
        ch_reference_unit, ch_reference_proteins
    )

    READ_ARM(
        SAMPLESHEET.out.read,
        ch_profiles_i, ch_profiles_ii, ch_profiles_vii, ch_decoys,
        ch_reference_unit, ch_reference_proteins
    )

    ch_calls      = ASSEMBLY_ARM.out.calls.mix(READ_ARM.out.calls)
    ch_candidates = ASSEMBLY_ARM.out.candidates.mix(READ_ARM.out.candidates)

    // --------------------------------------------------------- benchmark
    // Only with a truth set; a survey run without one is a normal use.
    if (params.truth) {
        BENCHMARKING(
            ch_calls,
            ch_candidates,
            SAMPLESHEET.out.all,
            channel.value(file(params.truth, checkIfExists: true))
        )
    }

    // ------------------------------------------------- spike-ins and LOD
    // Re-runs the read arm, aliased, on read sets with simulated viral reads
    // injected at a series of abundances.  Gated: no read simulator here.
    if (params.run_spike_in) {
        SPIKE_IN_LOD(
            SAMPLESHEET.out.read,
            ch_profiles_i, ch_profiles_ii, ch_profiles_vii, ch_decoys,
            ch_reference_unit, ch_reference_proteins
        )
    }

    workflow.onComplete {
        log.info """
        vscan finished: ${workflow.success ? 'OK' : 'FAILED'} (${workflow.duration})

        Results          ${params.outdir}
        Per-genome cost  ${params.outdir}/pipeline_info/trace_*.txt
                         realtime x cpus summed over tasks is the core-hour figure
                         for the full survey; peak_rss is what the next round of
                         memory requests should be sized from.
        """.stripIndent()
    }
}
