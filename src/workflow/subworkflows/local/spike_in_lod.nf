/*
 * SPIKE_IN_LOD -- inject simulated viral reads into real host read sets at a
 * series of abundances, re-run the read arm blind, and turn the result into a
 * limit of detection.
 *
 * The read arm is included here under an alias, so this is the same code path
 * as a real sample takes -- same hallmark library, same decoy gate, same
 * classifier, same thresholds -- with nothing in the channel telling it which
 * reads were injected.  The truth is rejoined only afterwards, in
 * SPIKEIN_TABLE, from SPIKE_IN's manifest.
 *
 * Gated behind params.run_spike_in because no HiFi read simulator is
 * installed on this farm (see modules/local/spike_in.nf).
 */

include { SPIKE_IN            } from '../../modules/local/spike_in.nf'
include { SPIKEIN_TABLE       } from '../../modules/local/spike_in.nf'
include { READ_ARM as READ_ARM_SPIKE } from './read_arm.nf'
include { LOD                 } from '../../modules/local/lod.nf'
include { PLOT_LOD            } from '../../modules/local/plots.nf'

workflow SPIKE_IN_LOD {
    take:
    ch_read_samples       // [ meta, files ] with meta.arm == 'read'
    ch_profiles_i
    ch_profiles_ii
    ch_profiles_vii
    ch_decoys
    ch_reference_unit
    ch_reference_proteins

    main:
    if (!params.spike_virus) {
        error "--run_spike_in needs --spike_virus pointing at the FASTA of the viral genome to inject"
    }
    if (!params.spike_abundances.contains(0)) {
        error "params.spike_abundances must include 0: the abundance-0 run is the blank control that the detection rule subtracts (see modules/local/spike_in.nf)"
    }

    def no_file = file("${projectDir}/assets/no_file.txt")

    // One spiked sample per (host read set x abundance).  The id carries the
    // abundance so that every file, publish path and trace row belongs to one
    // identifiable point on the curve.
    ch_spike_in = ch_read_samples
        .combine(channel.fromList(params.spike_abundances))
        .map { meta, files, abundance ->
            def spike_meta = meta + [
                id:              "${meta.id}_spike${abundance}",
                parent_id:       meta.id,
                spike_abundance: abundance
            ]
            tuple(spike_meta, files, abundance)
        }

    SPIKE_IN(
        ch_spike_in.map { meta, files, _abundance -> tuple(meta, files.reads) },
        file(params.spike_virus, checkIfExists: true)
    )

    // Re-assemble a full `files` map around the spiked reads: same host
    // assembly as the parent sample, and the methylation / genotype / sRNA
    // channels deliberately dropped -- simulated reads carry no MM/ML tags,
    // and a spiked read set has no genotype or sRNA data of its own.
    ch_spiked_samples = SPIKE_IN.out.reads
        .join(ch_spike_in.map { meta, files, _abundance -> tuple(meta, files) })
        .map { meta, spiked_reads, files ->
            tuple(meta, [
                screen:   spiked_reads,
                reads:    spiked_reads,
                assembly: files.assembly,
                bam:      no_file,
                genotype: no_file,
                srna:     no_file
            ])
        }

    READ_ARM_SPIKE(
        ch_spiked_samples,
        ch_profiles_i,
        ch_profiles_ii,
        ch_profiles_vii,
        ch_decoys,
        ch_reference_unit,
        ch_reference_proteins
    )

    ch_pooled_calls = READ_ARM_SPIKE.out.calls
        .map { _meta, f -> f }
        .collectFile(name: 'spikein_calls.tsv', keepHeader: true, skip: 1, sort: true)

    ch_pooled_manifest = SPIKE_IN.out.manifest
        .collectFile(name: 'spikein_manifest.tsv', keepHeader: true, skip: 1, sort: true)

    SPIKEIN_TABLE(ch_pooled_calls, ch_pooled_manifest)
    LOD(SPIKEIN_TABLE.out.results)
    PLOT_LOD(LOD.out.curve)

    emit:
    results = LOD.out.results
    curve   = LOD.out.curve
    figure  = PLOT_LOD.out.png
}
