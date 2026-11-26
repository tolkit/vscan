/*
 * SPIKE_IN -- simulate HiFi reads from a known viral genome and inject them
 * into a real host read set at a series of abundances.
 *
 * This is the limit-of-detection experiment, and it is the one that makes the
 * read arm's claim falsifiable: at what viral abundance, in reads per million
 * host reads, does the pipeline stop finding a virus it is known to contain?
 * The spiked read sets go back through the read arm unchanged and unlabelled
 * -- the pipeline is not told which reads are injected -- and the truth is
 * only rejoined afterwards, in SPIKEIN_TABLE, from this process's manifest.
 *
 * params.spike_abundances must include 0.  The 0 member is the blank control
 * and the detection rule needs it: a locus counts as detected at abundance a
 * if it appears in the spiked run and not in the control run over the same
 * host reads, which is what keeps host-derived false positives out of the
 * recall numerator.
 *
 *  ##  GATED OFF: params.run_spike_in, default false.  ##
 *
 * No HiFi read simulator is available as an environment module on this farm.
 * The call below is pbsim3 (`pbsim --strategy wgs --method qshmm`), which is
 * the usual choice for HiFi-like reads and needs the QSHMM model file from
 * its own distribution (params.pbsim_qshmm).  FLAG NAMES ARE PROVISIONAL
 * between pbsim2 and pbsim3 -- check them against the installed version
 * before opening the gate.
 *
 * To enable: install pbsim3, point --pbsim_qshmm at its QSHMM model, give
 * --spike_virus a FASTA of the viral genome to inject, and set
 * --run_spike_in.
 *
 * One limitation to state in the write-up rather than hide: simulated reads
 * carry no MM/ML tags, so a spike-in experiment cannot exercise the
 * methylation channel, and the LOD it measures is the LOD of the other seven
 * channels.
 */
process SPIKE_IN {
    tag "${meta.id}"

    publishDir "${params.outdir}/${meta.parent_id}/spikein", mode: params.publish_mode, pattern: "*.manifest.tsv"

    // Resources: ESTIMATE, loose -- never run here.  Simulating reads from a
    // genome of a few kb is trivial; the cost is writing out the host read set
    // with the simulated reads concatenated, one streaming pass over tens of
    // gigabases.  IO bound, hence modest cores and a long-ish time.
    cpus   4
    memory { 16.GB * task.attempt }
    time   { 8.h * task.attempt }

    input:
    tuple val(meta), path(reads)   // meta.spike_abundance carries the point on the curve
    path spike_virus

    output:
    tuple val(meta), path("${meta.id}.fastq.gz"), emit: reads
    path "${meta.id}.manifest.tsv",               emit: manifest

    script:
    def prefix    = meta.id
    def abundance = meta.spike_abundance
    """
    set -euo pipefail

    # How many host reads are we mixing into?  Abundance is defined per
    # million host reads, so this is the denominator.  seqkit stats -T column
    # 4 is num_seqs.
    host_reads=\$(seqkit stats -T ${reads} | awk 'NR == 2 { print \$4 }')
    want=\$(awk -v h="\${host_reads}" -v a=${abundance} 'BEGIN { printf "%d", (h / 1000000.0) * a }')

    # Normalise the host reads to gzipped FASTQ once, so the injected reads
    # can simply be appended (concatenated gzip members are valid gzip).
    case "${reads}" in
        *.gz) cp -L ${reads} host_reads.fastq.gz ;;
        *)    gzip -c ${reads} > host_reads.fastq.gz ;;
    esac

    if [ "\${want}" -gt 0 ]; then
        # Simulate deep, then take exactly the number of reads wanted: the
        # abundance series is then exact, rather than a function of however
        # many reads the simulator happened to emit at a given depth.
        pbsim \\
            --strategy wgs \\
            --method qshmm \\
            --qshmm ${params.pbsim_qshmm} \\
            --depth ${params.spike_depth} \\
            --genome ${spike_virus} \\
            --prefix sim

        cat sim*.fastq > sim_all.fastq
        available=\$(seqkit stats -T sim_all.fastq | awk 'NR == 2 { print \$4 }')
        if [ "\${available}" -lt "\${want}" ]; then
            echo "ERROR: simulated \${available} reads but \${want} are needed at abundance ${abundance};" >&2
            echo "       raise --spike_depth." >&2
            exit 1
        fi

        seqkit head -n "\${want}" sim_all.fastq \\
            | seqkit replace -p '^(\\S+)' -r 'vscanspike_{nr}' \\
            | gzip -c > spike_subset.fastq.gz

        cat host_reads.fastq.gz spike_subset.fastq.gz > ${prefix}.fastq.gz
        rm -f sim*.fastq sim_all.fastq spike_subset.fastq.gz
    else
        # abundance 0: the blank control.  Same host reads, no injection.
        mv host_reads.fastq.gz ${prefix}.fastq.gz
    fi
    rm -f host_reads.fastq.gz

    printf 'sample_id\\tparent_id\\tabundance_per_million\\thost_reads\\tinjected_reads\\tvirus\\n' \\
        > ${prefix}.manifest.tsv
    printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' \\
        '${prefix}' '${meta.parent_id}' '${abundance}' "\${host_reads}" "\${want}" '${spike_virus}' \\
        >> ${prefix}.manifest.tsv
    """
}

/*
 * SPIKEIN_TABLE -- rejoin truth to the blind runs.
 *
 * Turns the per-abundance calls plus the manifests into the single spike-in
 * results table that `vscan_classify.cli lod` consumes.  The detection rule
 * (a locus new relative to the abundance-0 control) lives in
 * bin/spikein_table.py next to a comment explaining it.
 */
process SPIKEIN_TABLE {
    publishDir "${params.outdir}/spikein", mode: params.publish_mode

    // Resources: ESTIMATE.  Two small tables joined in Python.
    cpus   1
    memory { 4.GB * task.attempt }
    time   { 1.h * task.attempt }

    input:
    path calls
    path manifest

    output:
    path "spikein_results.tsv", emit: results

    script:
    """
    set -euo pipefail

    spikein_table.py \\
        --calls ${calls} \\
        --manifest ${manifest} \\
        --out spikein_results.tsv
    """
}
