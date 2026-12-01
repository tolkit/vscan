# `vscan` workflow

Nextflow DSL2 skeleton for the DNA-virus discovery pilot. It screens eukaryotic
(mainly plant) genomes and PacBio HiFi reads for DNA viruses in Baltimore
classes I (large dsDNA), II (ssDNA / CRESS) and VII (pararetroviruses), and for
each viral sequence found sitting in a plant genome asks which of three things
it is: a dead fossil, a reactivatable integrated element, or a live episomal
infection.

The classification itself is not done here. It lives in the Python package at
`src/classify` (importable as `vscan_classify`), which this workflow invokes as
`python3 -m vscan_classify.cli <subcommand>` with `PYTHONPATH` set to
`params.classify_path` (default `<workflow>/../classify`). The package is not
assumed to be pip-installed anywhere.

Run on real data: five plant species, both arms, ten samples (`vscan_test5`,
2026-11-26/27). Measured cost per sample, from `results/pipeline_info/trace_test5.txt`
on 150k-read subsets (1.2–2.6 Gbp): `TRANSLATE` 44–46 min and single-threaded,
`LOCUS_COVERAGE` 8–10 min on 16 cores at 9.6 GB peak against a 64 GB request,
everything else under a minute. `TRANSLATE` is the wall-clock bottleneck it was
predicted to be and has not yet been split and scattered; a full ToL read set is
4–9× these subsets, so budget 3–7 h per sample.

## The two arms

**`assembly`** screens a published genome assembly. This is what existing
surveys do, and it is here as the control rather than as the result: it
establishes what the published assemblies contain, so that anything the read
arm finds and this arm misses is attributable to assembly curation and not to a
difference in library, threshold or method. Both arms share the same
`SCREEN` subworkflow — same hallmark library, same decoy gate, same classifier
— and differ only in the sequence handed to it.

**`read`** screens raw HiFi reads, and is the point of the project. Assembly
curation removes non-target sequence, so a virus that was episomal in the
sequenced tissue is often present in the raw reads and absent from the
published assembly. The evidence needed to classify it is contained within
single reads: a 20 kb read can carry a complete 2.7 kb circular genome several
times over, or carry a viral segment with host sequence on both sides. That is
why `EXTRACT_CANDIDATES` keeps the whole read around a hallmark hit rather than
trimming to the hit, and why `SELF_ALIGN` runs only in this arm.

Which evidence channels each arm can obtain:

| channel | assembly arm | read arm |
| --- | --- | --- |
| host flank (`MAP_TO_HOST`) | yes, but the locus's own position in the assembly is a trivial self hit that must be discounted | yes, and non-trivially: host sequence either side of the viral segment within one read is a junction pair |
| circularity (`SELF_ALIGN`) | no — the assembler has already collapsed tandem copies | yes |
| coverage (`LOCUS_COVERAGE`) | yes, when the samplesheet also gives `reads`: 211/216, 20/20, 98/98, 1/4 and 3/3 loci measured on the pilot | **no, and it fails silently** — see below |
| ORF integrity (`ORF_INTEGRITY`) | yes, with `--reference_proteins` | yes, with `--reference_proteins` |
| inverted repeats (`INVERTED_REPEATS`) | gated off, tool not installed | gated off, tool not installed |
| methylation (`METHYLATION`) | needs a `bam` with MM/ML; gated off | needs a `bam` with MM/ML; gated off |
| presence/absence, sRNA | passed through from the samplesheet | passed through from the samplesheet |

A channel that cannot be obtained for a sample is left **unmeasured**, not
negative. The workflow hands `BUILD_EVIDENCE` the `assets/no_file.txt`
placeholder for a missing channel, `BUILD_EVIDENCE` omits that flag entirely,
and the Python package leaves the cell empty. `no_flank` means the read was
mapped to the host assembly and no host sequence was found either side; an
empty `host_flank` cell means it was never mapped. Do not replace the
placeholder with an empty PAF or BED — that would read as a measured negative.

> **Known defect: the coverage channel is dead in the read arm** (found
> 2026-11-30, not yet fixed). `LOCUS_COVERAGE` maps the reads to the host
> assembly and then runs `samtools depth -b <loci.bed>` over that BAM. In the
> read arm the candidate windows are intervals **on reads**, so `loci.bed`
> names `m84047_240209_114632_s1/201461365/ccs` while the BAM's references are
> host contigs (`OZ073117.1`). Nothing matches, `samtools depth` exits 0, and
> `<sample>.depth.tsv` is written at 0 bytes. On the pilot that is all five
> read samples: 0 of 1,621 read-arm loci carry a `coverage_state`, after 8–10
> min on 16 cores and ~9 GB each. The call tables are not wrong — an
> unmeasured channel is reported empty, as above — but the channel that would
> show an episomal molecule's depth decoupling from the host median is
> unavailable in the one arm that could see an episomal molecule. The fix is to
> take the depth at the locus's **host** position from `MAP_TO_HOST`'s
> alignment, or to compute read-arm depth against the candidate windows
> themselves, not against the host BAM.

## The specificity gate

A candidate must beat its best decoy hit by a bit-score margin
(`--min_margin`, default 10) before `CLASSIFY` will label it. The decoy library
is the host sequence that mimics viral hallmarks: LTR retrotransposon and
Metaviridae reverse transcriptases, helitron HUH endonucleases, Polinton capsid
and packaging genes. `HMMSEARCH_DECOYS` searches it over the same proteins with
the same thresholds as `HMMSEARCH_PROFILES`, so the two scores are comparable.

The margin is an empirical question, not a constant, which is why `CLASSIFY`
writes rejected rows to their own table rather than dropping them, and why
`BENCHMARK` re-scores the whole candidate table across `--sweep_margin`
(default `0:40:1`).

## Samplesheet

`--input` is a CSV with a header row. Required columns first:

| column | required | meaning |
| --- | --- | --- |
| `sample_id` | yes | unique, filename-safe; used as the prefix of every output file, as the publish directory and as `--sample-id`. A ToL id (`daAraThal1`) is ideal. |
| `species` | yes | passed through as `--species`. |
| `taxid` | yes | NCBI taxid; carried in the locus table. |
| `arm` | yes | `assembly` or `read`. |
| `assembly` | yes | path to the host assembly FASTA. In the assembly arm this is also the sequence screened; in the read arm it is the mapping target for the host-flank and coverage channels. |
| `reads` | for `arm=read` | HiFi FASTQ or FASTA, gzipped or not. Optional in the assembly arm, where supplying it enables the coverage channel. |
| `assembly_accession` | no | free text, for provenance in the output tables. |
| `bam` | no | **aligned** HiFi BAM retaining MM/ML base-modification tags. The only possible source for the methylation channel. |
| `genotype` | no | presence/absence TSV across individuals. Produced outside this workflow; no process computes it. |
| `srna` | no | 21–24 nt small RNA profile TSV per locus. Produced outside this workflow; no process computes it. |

`assets/samplesheet_example.csv` shows the shape with placeholder paths; it
will not run as-is. Validation is strict and happens before any job is
submitted: an unreadable path in row 40 fails in the first second rather than
after 39 genomes have been mapped. Duplicate `sample_id`s are rejected, because
they would collide in `publishDir` and overwrite each other.

`tol -f <ToL id>` and `tol -p <ToL id>` print the assembly and species
directory paths for DToL samples, which is the quickest way to fill the
`assembly` and `reads` columns.

## Running on the farm

```bash
module load nextflow/25.10.4-11177

nextflow run src/workflow/main.nf -profile farm \
    -work-dir /lustre/scratch122/tol/teams/blaxter/$USER/vscan/work \
    --input samplesheet.csv \
    --profiles_class_i   data/hmm/class_i.hmm \
    --profiles_class_ii  data/hmm/class_ii.hmm \
    --profiles_class_vii data/hmm/class_vii.hmm \
    --decoy_library      data/hmm/decoys.hmm \
    --reference_proteins data/ref/viral_proteins.faa \
    --outdir results
```

`nextflow run src/workflow/main.nf --help` lists the parameters.

Three profiles: `standard` (local execution, test-sized inputs only), `farm`
(LSF) and `test` (small resource ceilings plus the example samplesheet; combine
it as `-profile test,farm`).

Farm specifics, all in `conf/farm.config`:

- **The work directory must be on Lustre.** The module tools are
  singularity/shpc wrappers under `/software/treeoflife/shpc` and can only see
  paths under `/lustre`, `/nfs`, `/software` and `/data`. A work directory
  under `/tmp` or anywhere else fails inside the container with missing inputs.
  It is passed with `-work-dir` on the command line rather than set in the
  config, so it is never silently wrong.
- **`TMPDIR` is `/tmp` inside every job**, set in `nextflow.config`. Node-local,
  never Lustre: tools in this group have run ~30× slower with scratch on
  Lustre. The `samtools sort` in `LOCUS_COVERAGE` uses it explicitly.
- **Memory** comes entirely from each process's `memory` directive, with
  `executor.perJobMemLimit = true` so the `-M` Nextflow emits is per job rather
  than per core. Nextflow 25.10 also emits the `-R 'select[mem>N] rusage[mem=N]'`
  half and `span[hosts=1]` by itself, so **do not add a `clusterOptions` closure
  for memory or span**: LSF rejects a duplicate `span` section and every
  multi-core process becomes unsubmittable, while single-core ones survive, so
  the breakage first appears at `MAP_TO_HOST`. `conf/farm.config` carries the
  long form of this note.
- **Queue** is chosen from each process's `time`: ≤12 h `normal`, ≤48 h `long`,
  ≤7 d `week`, longer `basement`. A process that doubles its time on retry can
  therefore change queue on retry, which is intended.
- **Retries**: an LSF memory kill (exit 130–145) retries with `memory` scaled
  by `task.attempt`, i.e. at double the request, rather than retrying the same
  request. This group has hit `TERM_MEMLIMIT` often enough to make that the
  default rather than something to remember.

Module versions are pinned exactly, per process, in `conf/farm.config`:
`hmmer/3.4--hdbdd923_1`, `minimap2/2.28--he4a0461_1`,
`samtools/1.19.2--h50ea8bc_1`, `prodigal/2.6.3--h031d066_7`,
`seqkit/2.10.0--h9ee0642_0`, `bedtools/2.31.1--hf5e1c6e_1`,
`blast/2.15.0--pl5321h6f7f691_1`.


## Recovering whole genomes

`RECOVER_GENOME` runs after `CLASSIFY` in both arms. Where a read is
concatemeric it carries a complete circular genome several times over, and this
step collapses those copies into one closed sequence:

1. `vscan_classify recover copies` cuts each concatemer at its repeat period
   (refined from the self-alignment offset against the sequence itself).
2. `mafft --auto` aligns each locus's copies, so an indel in one copy becomes a
   gap column instead of shifting every downstream base of that copy. Indels
   are the dominant HiFi error mode, which is why an aligner is in the loop.
3. `vscan_classify recover consensus` takes a per-column majority, drops
   gap-majority columns, and rotates to a canonical start (or to
   `--origin_motif` when given).

All three steps run inside one task rather than one task per locus: a sample
can have tens of circular loci and each alignment takes well under a second, so
per-locus tasks would spawn thousands of work directories for no gain, and this
filesystem's file-count quota is nearly full.

Outputs per sample: `<id>.genomes.fa` (headers carry length, copy count,
closure evidence, mean support and the classifier's call) and
`<id>.genomes.tsv` (the numbers that decide whether to trust a sequence).

Params: `recover_min_copies` (default 2 — two copies mean one observed
head-to-tail junction, which demonstrates the circle), `recover_min_unit_bp`,
`recover_max_unit_bp`, `origin_motif` (null by default).

Class I viruses do not fit inside a read, so no genome is recovered for them
and the process simply finds no eligible loci. Assembly over the candidate
reads is the right tool there and is not attempted here.

## Processes gated off, and what would need installing

Each of these has its real invocation written out in its module file, with the
flags it would be called with, and is gated behind a parameter so the workflow
never pretends it can run. None of these tools is an environment module on this
farm.

| process | param | tool needed | notes |
| --- | --- | --- | --- |
| `INVERTED_REPEATS` | `--run_inverted_repeats` | EMBOSS `einverted` | Install EMBOSS as a module and add it to the `withName: 'INVERTED_REPEATS'` directive. Alternatively substitute `blastn -strand minus` from the already-available blast module and change the parser; that loses einverted's gap model. |
| `METHYLATION` | `--run_methylation` | pb-CpG-tools (`aligned_bam_to_cpg_scores`) | Flag names in the module file follow pb-CpG-tools v2 and must be checked against whatever release is installed — v1 had a different interface. Also needs a `bam` column. See the open question below. |
| `BASELINE_CAULIFINDER` | `--run_baseline_caulifinder` | CAULIFINDER | **Flag names are provisional.** CAULIFINDER is distributed as a Snakemake pipeline with a config file, so the entry point may be a `snakemake --configfile` call rather than one executable. Confirm the interface before opening the gate. |
| `BASELINE_GENOMAD` | `--run_baseline_genomad` | geNomad + its database | `genomad end-to-end` is the documented invocation; `--splits` bounds peak memory. Needs `--genomad_db` pointing at a database downloaded separately (`genomad download-database`). This workflow downloads nothing. |
| `SPIKE_IN` / `LOD` | `--run_spike_in` | pbsim3 (HiFi read simulator) | **Flag names are provisional** between pbsim2 and pbsim3. Needs `--spike_virus` (a FASTA of one known viral genome) and `--pbsim_qshmm` (the QSHMM model from the pbsim distribution). |

### Open question for week one: do the MM/ML tags survive deposition?

The methylation channel depends on per-read 5mC calls, which live in the MM and
ML tags of a PacBio BAM. Whether deposited Darwin Tree of Life HiFi data retains
those tags, or whether the reads were converted to FASTQ before deposition, is
unresolved and needs checking before pb-CpG-tools is worth installing. If the
tags were dropped at deposition then this channel is simply unobtainable from
public data, and the methylation axis can only be exercised on samples where
the group holds the original unaligned BAM. The check is one command on one
deposited BAM:

```bash
samtools view <deposited.bam> | head -n 1000 | grep -c -E 'MM:Z|ML:B'
```

`METHYLATION` itself refuses to run on a BAM with no such tags in its first
2000 records, rather than producing a BED of zeros that would read as
"measured, unmethylated".

## Benchmark, baselines and limit of detection

`BENCHMARKING` runs when `--truth` is given (a survey run without a truth set
is a perfectly normal use). It pools the per-sample calls and candidate tables,
runs whichever baselines are enabled over the same inputs, and calls
`vscan_classify.cli benchmark` with the margin sweep, then plots the PR curve.

The claim the baselines test is narrow and should stay narrow in the write-up:
not that vscan is better at what CAULIFINDER and geNomad do, but that it
recovers class II and episomal material that an assembly-oriented caulimovirid
finder and a microbially-trained general virus identifier are not built to see.

`SPIKE_IN_LOD` injects simulated reads from a known viral genome into a real
host HiFi read set across `--spike_abundances` (viral reads per million host
reads) and re-runs the read arm, aliased, on each spiked set. The re-run is
blind: nothing in the read set or the call table says which reads were
injected. Truth is rejoined afterwards by `bin/spikein_table.py`, whose
detection rule is "a locus present in the spiked run and absent from this
host's own abundance-0 control". That is why `params.spike_abundances` must
include 0 — the control subtracts host-derived false positives from the recall
numerator — and the workflow refuses to start the spike-in arm without it.

One limitation to state rather than hide: simulated reads carry no MM/ML tags,
so a spike-in experiment cannot exercise the methylation channel, and the limit
of detection it measures is the limit of detection of the other seven.

## Where the runtime and memory evidence comes from

Nextflow's own `trace`, `report` and `timeline` are enabled in
`nextflow.config` and land in `${params.outdir}/pipeline_info/`. Nothing is
hand-rolled.

`pipeline_info/trace_<timestamp>.txt` is the file the **"n core-hours for the
full survey"** figure is read off: `realtime × cpus` summed over tasks, which
can be grouped by `process` for the per-step breakdown and by `tag` (the
`sample_id`) for the per-genome cost. The same file's `peak_rss` and
`peak_vmem` columns are what the next round of memory requests should be sized
from — the figures currently in the process definitions are labelled estimates
and will be wrong.

Every process carries `cpus`, `memory` and `time` next to a comment saying
where the figure came from and that it is an estimate. The two expected to
dominate are `LOCUS_COVERAGE` (mapping a full HiFi read set to a multi-Gbp
assembly) and `TRANSLATE` (prodigal is single-threaded, and the read arm hands
it a whole read set; if the trace shows it dominating, split the reads with
`seqkit split2` and scatter).

## Layout

```
src/workflow/
  main.nf                              entry point, parameter checks, arm wiring
  nextflow.config                      params, profiles, trace/report/timeline, TMPDIR
  conf/base.config                     retry policy shared by all profiles
  conf/farm.config                     LSF executor, queue bands, memory, module versions
  conf/test.config                     small resource ceilings
  modules/local/translate.nf           prodigal -p meta
  modules/local/hmmsearch_profiles.nf  hallmark search, three Baltimore libraries
  modules/local/hmmsearch_decoys.nf    the specificity gate's competing scores
  modules/local/extract_candidates.nf  hits -> loci BED, flank BED, locus table, FASTA
  modules/local/map_to_host.nf         host-flank channel (minimap2 PAF)
  modules/local/self_align.nf          circularity channel (minimap2 PAF)
  modules/local/locus_coverage.nf      depth at loci + host median depth
  modules/local/orf_integrity.nf       tblastn -> frameshifts, premature stops
  modules/local/inverted_repeats.nf    einverted            [GATED]
  modules/local/methylation.nf         pb-CpG-tools         [GATED]
  modules/local/build_evidence.nf      vscan_classify evidence
  modules/local/classify.nf            vscan_classify classify
  modules/local/benchmark.nf           vscan_classify benchmark, with margin sweep
  modules/local/baseline_caulifinder.nf                     [GATED]
  modules/local/baseline_genomad.nf                         [GATED]
  modules/local/spike_in.nf            SPIKE_IN + SPIKEIN_TABLE   [GATED]
  modules/local/lod.nf                 vscan_classify lod
  modules/local/plots.nf               vscan_classify plot pr | plot lod
  subworkflows/local/samplesheet.nf    read, validate and branch the samplesheet
  subworkflows/local/screen.nf         the shared core, shared by both arms
  subworkflows/local/assembly_arm.nf   assembly arm
  subworkflows/local/read_arm.nf       read arm (also aliased for the spike-ins)
  subworkflows/local/benchmarking.nf   pooling, baselines, benchmark, PR figure
  subworkflows/local/spike_in_lod.nf   spike-ins, blind re-run, LOD figure
  bin/candidate_loci.py                hallmark hits -> candidate loci (see below)
  bin/orf_integrity.py                 tblastn table -> ORF integrity per locus
  bin/spikein_table.py                 blind runs + manifest -> spike-in results
  assets/no_file.txt                   optional-input placeholder
  assets/samplesheet_example.csv       column reference, placeholder paths
```

## Open interfaces with the Python package

Four things the workflow cannot settle on its own. All four are places where
the skeleton has made a documented choice that may need changing once
`vscan_classify` is finished.

1. **Who defines a locus.** `vscan_classify.cli evidence --hits` re-derives
   loci from the domtblout table, but the workflow needs loci *before* that, to
   measure depth, map flanks and annotate repeats. `bin/candidate_loci.py`
   currently owns the definition — `<sample_id>__<seq_id>__<start>_<end>`, the
   hallmark envelope widened by `--flank_bp` and clipped to the sequence — and
   the two implementations must agree on it or the per-locus channels will not
   join. The clean fix is a `vscan_classify.cli loci` subcommand that both
   sides call; `EXTRACT_CANDIDATES` would then invoke it instead.
2. **How `evidence` gets the Baltimore class of a hit.** The three
   sub-libraries are searched separately and their domtblout tables
   concatenated into the one `--hits` file the contract allows, so the class is
   not recoverable from that file alone. `HMMSEARCH_PROFILES` therefore also
   publishes `<sample>.profile_classes.tsv` (`profile_id` → class, built with
   `hmmstat` so it cannot drift from the libraries actually searched), and
   `bin/candidate_loci.py` uses it. There is no CLI flag for it; either the
   profile names should carry the class, or `evidence` should take this map.
3. **`taxid` and `assembly_accession`.** `Locus` in `schema.py` carries both,
   but `evidence` takes only `--sample-id`, `--species` and `--arm`. The
   workflow puts both in `<sample>.loci.tsv`; they will be empty in
   `candidates.tsv` unless `evidence` learns to accept them (or reads the locus
   table).
4. **Column names of the derived channel tables.** `orfs.tsv`, `repeats.tsv`
   and the spike-in results table are produced here and read there. The
   columns written are `orf_frameshifts`, `orf_premature_stops`,
   `orf_coverage` (plus `orf_best_reference`, `orf_best_bitscore`) for ORF
   integrity; `ir_count`, `ir_best_score`, `ir_best_arms`, `ir_gaps` for
   repeats, with present/absent left as a threshold for the Python side; and
   the set listed at the top of `bin/spikein_table.py` for the spike-ins. All
   are keyed on `locus_id`.

One more thing the workflow cannot enforce: in the assembly arm, a candidate
locus always aligns to its own position in the host assembly, so `evidence`
must discount that self hit before reading `flanks.paf`. The PAF carries the
target name and coordinates and the `locus_id` carries the source `seq_id` and
span, so the information is there.
