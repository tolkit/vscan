# `vscan-classify`

Classify a DNA-virus locus found in a eukaryotic genome as one of three
things, and benchmark how well that classification works.

| Label | What it means |
| --- | --- |
| `integrated_silenced` | a fossil: integrated and not capable of reactivating |
| `integrated_reactivatable` | integrated, intact and de-repressed enough to release virus |
| `episomal` | a free, replicating molecule |
| `unresolved` | the evidence does not support any of the three |

## The rule that matters

Classification runs on two axes, and they are decided by different evidence.

**Structure** — integrated or free — is settled by two channels only:

* host sequence flanking the viral segment **within one read**, and
* read circularity (a circular read, or head-to-tail tandem copies of one unit).

Both are structural demonstrations contained in a single HiFi molecule. A 20 kb
read can carry a complete 2.7 kb circular genome several times over, or carry a
viral segment with host sequence on both sides.

The two channels are weighed asymmetrically, on purpose. Host sequence on
**both** sides is required to claim integration, because a single junction
could be a chimeric read or the end of the molecule. But a single junction is
still a junction, and a genuinely free molecule has none — so `one_flank` is
enough to **block** a free call without licensing an integrated one. Circularity
plus `one_flank` returns `unresolved`, with the disagreement reported as a
conflict. `no_flank` is a measured absence of a junction and leaves a free call
standing; an empty flank cell says nothing either way.

### What circularity is allowed to show (and what it is not)

Circularity is the weaker of the two structural channels, because far more
things make a read self-align than a circular molecule. Five of them were
found in the pilot's own output on 2026-11-30, and between them they had
produced **every positive call it made**. Each is now refused in
`evidence.circularity_state` rather than reported and left to the reader:

| Refused | Because |
| --- | --- |
| reverse-strand self-alignment | an inverted repeat is a hairpin, not a tandem array; on the pilot, 62–80% of non-trivial self-alignments in two species |
| a local repeat that does not span the read | a rolling-circle concatemer *is* the molecule (`min_tandem_span_fraction`) |
| the read's own diagonal, at any block length | `offset == 0` is the sequence against itself; a diagonal trimmed to 91.8% used to fall through and return `circular`, which is one of the pilot's 14 positive calls on its own |
| closure that misses the hallmark | if a molecule carries the unit twice, the hallmark is in both copies. A host repeat either side of one integrated copy also makes the suffix match the prefix, and that was 10 of the pilot's 15 non-linear verdicts |
| a period no virus of that class can have | the period is the length of the molecule being claimed, so it is checked against `schema.VIRAL_UNIT_BP`. A 344 bp satellite monomer is not a caulimovirid, and a class I genome cannot close inside a HiFi read at all |

The period is written to `tandem_unit_bp` whether it is accepted or refused,
because the lesson of the first run is that a number nothing asserts on is not
a check.

On the five-species pilot these five gates take the non-linear verdicts from
15 to **2**, both `circular` with periods of 8,325 bp and 8,092 bp over a
`Caulimovir_coat_dom` hit — caulimovirid-length units, which is what a real one
would look like.

**A free copy has to be a different molecule.** `circularity` is measured on the
same window as `host_flank`, so when a read carries host sequence on both sides
*and* self-aligns, that is one molecule claimed to be integrated and free at
once. `resolve_structure` records it as a conflict and keeps the integrated
call; it does not read it as a free copy alongside the integrated one, which is
what gave the pilot 14 confident `integrated_reactivatable` calls. The real
case — the endogenous banana streak virus situation — needs a free copy on
another read, which arrives as `free_copy_read_id`. **No process computes that
yet**, so the activity axis currently rests on the ORF channel alone, and that
needs `--reference_proteins`.

Coverage ratio, read-level 5mC, ORF integrity, inverted repeats,
presence/absence across individuals and the small-RNA profile are
**corroboration**. They move the confidence, they are reported, and they can
never settle structure. A locus with no structural evidence returns
`unresolved` however suggestive the rest of the panel looks.

That rule is enforced in one place, `classify.resolve_structure`, and tested
directly in `tests/test_classify.py::TestUnresolvedRule`.

**Activity** — silenced or reactivatable — applies only to integrated loci.
Intact ORFs are necessary for reactivation, so a disrupted unit is a fossil
whatever else it shows. Among intact units, 5mC and the small-RNA profile
separate repressed from de-repressed. Observed replication at an integrated
locus outranks both — the endogenous banana streak virus situation, where an
integrated element releases infectious virus — but the free molecule has to be
a *different* read from the one carrying the host junctions, for the reason
below.

## The eight evidence channels

| Channel | How it is measured | What it points to |
| --- | --- | --- |
| `host_flank` | align the read to the host assembly; host match required on both flanks to claim integration, one flank blocks a free call | integration at that locus in that individual |
| `circularity` | self-alignment of the read: same-strand, read-spanning, over the hallmark, at a period the Baltimore class allows | active rolling-circle replication, on *that* molecule |
| `coverage_state` | depth of mapped HiFi reads against the host genome median | near 1x or 0.5x fits integration; decoupled depth fits an episomal molecule |
| `orf_integrity` | ORF prediction plus reference alignment; frameshifts and premature stops | intact ORFs are necessary for reactivation; disrupted indicates a fossil |
| `inverted_repeat` | repeat annotation of the flanking sequence | the recombination model for endogenous banana streak virus release requires them |
| `methylation_state` | MM and ML tags in the HiFi BAM, summarised with pb-CpG-tools | heavy methylation fits silenced integrated material; low fits an active molecule |
| `presence_absence` | genotype the locus across the sampled plants | fixed fits ancient integration; segregating or absent fits recent integration or episomal virus |
| `srna_profile` | sRNA-seq, or public RNA-seq from the same individual | 24 nt fits RNA-directed DNA methylation; 21-22 nt fits an antiviral response to active virus |

An empty cell means **not measured**, which is different from a measured
negative: `no_flank` says we looked and found nothing, an empty cell says we
never looked. Only the first two channels can produce a verdict.

Every numeric cutoff lives in `evidence.Thresholds`, in one place, so the panel
can be re-derived with one changed number. The values a run used belong in the
methods text.

## Install and run

Nothing beyond the standard library is needed for the core. `matplotlib` is
needed only for `plot`.

```bash
# No install required -- point PYTHONPATH at this directory:
export PYTHONPATH=/software/team301/vscan/src/classify
python3 -m vscan_classify.cli --help

# Or install it:
pip install -e /software/team301/vscan/src/classify
vscan-classify --help
```

### The pipeline, stage by stage

```bash
# 1. Join tool output into one candidate locus per hallmark hit.
#    Only --hits and --out are required; a channel with no input is left empty.
python3 -m vscan_classify.cli evidence \
    --hits profiles.domtblout --decoys decoys.domtblout \
    --orf-faa proteins.faa \
    --flanks host.paf --self-align self.paf \
    --depth locus.depth --host-median 38.4 \
    --orfs orf_integrity.tsv --methyl cpg.bed \
    --profile-spec ../libraries/spec/class_vii.tsv \
    --decoy-spec ../libraries/spec/decoys.tsv \
    --sample-id S1 --species "Musa balbisiana" --arm read \
    --out candidates.tsv

# 2. Filter on the decoy bit-score margin, then classify what survives.
python3 -m vscan_classify.cli classify \
    --candidates candidates.tsv --out calls.tsv \
    --rejected rejected.tsv --summary classify.json

# 3. Score against the truth set, including the margin sweep.
python3 -m vscan_classify.cli benchmark \
    --calls calls.tsv --truth ../../data/truthset/truth_set.tsv \
    --candidates candidates.tsv --sweep-margin 0:40:1 \
    --baseline caulifinder=caulifinder.tsv --baseline genomad=genomad.tsv \
    --out-dir results/

# 4. Limit of detection from the spike-in series, and the depth it implies.
python3 -m vscan_classify.cli lod \
    --spike-ins spikein_results.tsv --out-dir results/ \
    --target-recall 0.95 --pilot-depth-gb 30 \
    --expected-abundance 50 --expected-abundance 500 \
    --cost-per-gb 25 --budget 8900

# 5. The two figures.
python3 -m vscan_classify.cli plot pr  --metrics results/pr_curve.tsv --out pr.png
python3 -m vscan_classify.cli plot lod --curve results/lod_curve.tsv --out lod.png
```

## The decoy margin

A candidate must beat its best decoy hit by a bit-score margin before it is
classified at all. The default is **10**, the value set empirically by the
published recommendation on endogenous viral elements in transcriptomic data.

The benchmark sweeps the margin rather than trusting it: `pr_curve.tsv` and the
left-hand figure show what the choice costs and buys on this truth set.

The comparison is made per ORF — the best profile hit against the best decoy hit
on the *same* ORF — which is the comparison the margin is meant to be. A
candidate with no decoy hit scores its full profile bit score; a row the
hallmark search never supported scores minus infinity and can never survive.

## How the benchmark counts things

This decides whether the numbers mean anything, so it is stated rather than
implied.

* An `unresolved` call, or no call row at all, is an **abstention**. It costs
  recall and is invisible to precision. Abstaining can never improve the
  headline precision figure for free, and the **resolution rate** is reported
  next to it.
* A truth row labelled `decoy` must receive no call. Any scored label on a decoy
  is a false positive for that class, so decoy specificity flows into precision
  rather than sitting in a table nobody reads.
* Calls for loci absent from the truth set cannot be scored either way. They are
  counted and reported, never silently dropped.
* Macro averages run over the classes the truth set actually represents. A class
  with no labelled loci is a gap in the truth set, not a classifier failure, and
  averaging a zero in would hide the difference.

Baseline comparison against Caulifinder and geNomad is deliberately a
**detection** comparison, not a classification one: those tools detect viral
sequence, they do not sort integrated from episomal. The claim it supports is
the narrow, checkable one — not that this pipeline is better, but that it
recovers class II and episomal material the others are not built to see.

## The limit of detection

`lod` fits recall against spiked abundance and reads the limit off the curve.
Two figures come back and both should be reported: the **fitted** limit,
interpolated from a Hill curve, and the **empirical** one, the lowest *tested*
abundance whose pooled recall met the target. A fitted limit outside the tested
range is flagged as extrapolated, and an extrapolated limit is not a
measurement.

The depth arithmetic is stated rather than assumed, because it is the step a
reviewer can argue with. Recall is taken to depend on the expected number of
informative viral reads, which is abundance times depth, not either alone. So

```
required_depth_gb = pilot_depth_gb * lod_molecules_per_gb / expected_abundance
```

and samples per budget is division from there. This is what replaces a host
coverage target: sequencing whole plant genomes at 15-20x to find episomal
viruses spends almost the whole budget on host DNA, and host coverage is the
wrong target for a low-abundance viral molecule.

The caveat that belongs next to the number in any write-up: a spike-in is
cleaner than a real infection, so a limit of detection from simulation is
optimistic.

## Recovering whole genomes

Rolling-circle replication puts head-to-tail copies of a small circular genome
into one molecule, so a HiFi read across that product carries the genome
several times over. `recover` turns those copies into a single closed sequence.

```bash
# One-shot, no aligner: positional majority over exact-period splits.
python3 -m vscan_classify.cli recover run \
    --candidates candidates.tsv --candidate-fasta candidates.fa \
    --calls calls.tsv --self-align self.paf \
    --out-fasta genomes.fa --out-table genomes.tsv

# The route to use for anything reported: align the copies first.
python3 -m vscan_classify.cli recover copies   --candidates candidates.tsv \
    --candidate-fasta candidates.fa --calls calls.tsv --out-dir copies/
for f in copies/*.copies.fa; do mafft --auto --quiet "$f" > "aln/$(basename $f)"; done
python3 -m vscan_classify.cli recover consensus \
    --alignments aln/ --index copies/index.tsv \
    --out-fasta genomes.fa --out-table genomes.tsv
```

**Align the copies for anything you report.** A single inserted base shifts
every downstream column of that copy, and only an alignment absorbs it into one
gap column. Indels are the dominant HiFi error mode, so the no-aligner path is
for a quick look and for tests.

**What it will and will not do.**

| | |
| --- | --- |
| Class II (2–3 kb) | fits a 20 kb read five or six times; best case |
| Class VII (7–8 kb) | fits twice, so one junction and one round of averaging |
| Class I (100 kb+) | does **not** fit in a read; no genome is recovered, and assembly over the candidate reads is the right tool |

Selection is on the measured `circularity` channel, not on the final label, so
an *integrated* element releasing circles — the reactivatable case — is
recovered too. That is the most interesting genome in the dataset. The call
travels into the FASTA header so a released genome is never confused with one
that was never integrated.

**What the consensus is and is not.** Each tandem copy was synthesised
separately by the replicating polymerase and sequenced independently, so
**sequencing error averages out** across them. It is not population diversity:
this is one molecule sequenced well, not a consensus over the viral swarm in
the plant. A variant genuinely in the template is in every copy and is kept.

**The circle is demonstrated, not assumed.** Two whole tandem copies mean the
head-to-tail junction between them was observed inside a single molecule, which
is the evidence the template was circular (`closure_evidence=tandem_junction`).
A read whose suffix matches its own prefix shows the same thing a different way
(`self_overlap`). Anything with neither is written out as `closed=no` rather
than quietly stitched.

Every genome is rotated to a **canonical** start — the lexicographically least
rotation of the sequence or its reverse complement, via Booth's algorithm — so
the same circle always spells the same way and duplicates are detectable.
`--origin-motif TAATATTAC` instead rotates to the conserved nonanucleotide at
the geminivirus rolling-circle origin; it is opt-in because nanovirus and
circovirus origins differ, and a wrong origin is worse than an arbitrary one.
When the motif is absent the genome falls back to canonical and the row says so.

`genomes.tsv` carries the numbers that decide whether to trust a sequence:
copy count, mean and minimum per-position support, ambiguous positions, gap
columns dropped, identity between copies, and the closure evidence.

## The truth set

```bash
python3 -m vscan_classify.cli truthset template --out truth_set.template.tsv
# ... fill every TODO ...
python3 -m vscan_classify.cli truthset validate truth_set.tsv
```

The validator **fails** while any required field is still `TODO`. That is
deliberate: a half-filled truth set scores perfectly well and means nothing, and
the resulting precision figure would go into a grant application. See
`../../data/truthset/README.md`.

## Tests

The tests are plain `unittest.TestCase` classes, so they run with the standard
library alone and under `pytest` unchanged if it is installed.

```bash
cd /software/team301/vscan/src/classify
PYTHONPATH=. python3 -m unittest discover -s tests          # 177 tests
PYTHONPATH=. python3 -m unittest discover -s tests -v       # verbose
PYTHONPATH=. python3 -m pytest tests                        # if pytest is available
```

Set `MPLCONFIGDIR` to a writable directory if matplotlib complains about its
cache on this filesystem:

```bash
export MPLCONFIGDIR="${TMPDIR:-/tmp}/mplconfig"
```

## Figures

Colours come from the project's data-visualisation reference palette and were
validated rather than chosen by eye: the three-slot categorical set clears the
colour-vision-deficiency and normal-vision separation gates in both light and
dark modes. Two of the three light-mode hues sit below 3:1 contrast against
white, which obliges relief, so every series carries a visible direct label as
well as a legend entry, and `pr_curve.tsv` / `lod_curve.tsv` are the table view.
`--dark` selects the dark-mode steps, which are re-stepped for a dark surface
rather than flipped.

## Module map

| Module | Responsibility |
| --- | --- |
| `schema.py` | the data contract: candidate loci, calls, truth rows, their TSVs |
| `evidence.py` | tool output in, channel states out; every numeric cutoff |
| `classify.py` | the decision procedure, including the structural rule |
| `benchmark.py` | precision, recall, F1, confusion matrix, margin sweep, baselines |
| `lod.py` | limit of detection from the spike-in series, and the depth plan |
| `recover.py` | tandem copies to a closed circular genome |
| `truthset.py` | the fillable template and its validator |
| `plots.py` | the two pilot figures |
| `cli.py` | the subcommands the workflow drives |
