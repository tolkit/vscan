# The vscan pilot

The question is not which viruses exist. It is, for a viral sequence sitting in
a plant genome: **is it a dead fossil, a reactivatable element, or a live
infection — and what decides which?**

That question is open in the literature. Endogenous caulimovirids are typically
methylated and carry repressive H3K9me2 marks, but few angiosperms have been
studied, and whether identical element clusters reflect recent viral extinction
or undetected infection is unresolved. Replication-competent endogenous banana
streak viruses in *Musa balbisiana* do produce infectious virus, but only in
interspecific hybrids and only after stress, so reactivation is known to be
conditional on host genotype and stress. Whether that generalises beyond *Musa*
is unknown.

## What the pilot has to produce

Not a novel virus. A reviewer who writes "no preliminary data" wants evidence
that the method works, and that is far cheaper to produce than evidence that the
answer is interesting. Finding a novel virus in three months is luck;
demonstrating measured sensitivity is work.

| Output | Produced by |
| --- | --- |
| Precision-recall table on labelled loci | `vscan-classify benchmark` → `metrics.tsv` |
| Three-way confusion matrix | `benchmark` → `confusion.tsv` |
| Precision-recall curve across margins | `benchmark --candidates` → `pr_curve.tsv`, then `plot pr` |
| Limit of detection, molecules per Gb | `vscan-classify lod` → `lod_summary.json`, then `plot lod` |
| One annotated read: host flank, viral unit, host flank | the `read` arm; the evidence columns in `candidates.tsv` |
| Viral sequence in reads but absent from the matching assembly | the two arms compared |
| Baselines: Caulifinder and geNomad on the same truth set | `benchmark --baseline` → `baselines.tsv` |
| Complete circular genomes from concatemeric reads | `vscan-classify recover` → `genomes.fa`, `genomes.tsv` |
| Runtime and memory per genome | the Nextflow trace, `src/workflow/` |

The benchmark is the critical path. Everything else can be thinner than planned
and the pilot still stands; without the precision-recall table there is no
preliminary data at all.

## The two arms

```
assemblies ──> hallmark search ──> decoy filter ──> classify ──> calls
                                                      ▲
raw HiFi reads ─> hallmark search ─> decoy filter ────┘
```

Both arms run the same classifier. The difference is what they can see.

Published surveys screen **assemblies**. But assembly curation removes
non-target sequence, so an episomal virus present in the sequenced tissue is
discarded by construction. That makes the **read** arm the one nobody has run,
and the Darwin Tree of Life raw data an untapped survey of live eukaryotic DNA
viruses. The reads are public, so the pilot costs compute and nothing else.

Two gaps in the recent literature the pilot claims explicitly:

* The survey of endogenous dsDNA elements across 37,254 eukaryotic assemblies
  covered Baltimore class I only, excluding the pararetroviruses (class VII) and
  single-stranded DNA viruses (class II) that between them are essentially the
  entire plant DNA virome.
* The endogenous caulimovirid host-range study is reverse-transcriptase-profile
  based, so it cannot see CRESS viruses either.

Nobody has screened the single-stranded DNA fraction of plant genomes
systematically.

## How a candidate is classified

A single HiFi read is often long enough to settle the question by itself: a
20 kb read can carry a complete 2.7 kb circular genome several times over, or
carry a viral segment with host sequence on both sides.

Structure — integrated or free — is decided by **two channels only**: host
sequence flanking the viral segment within one read, and read circularity.
Coverage, methylation, ORF integrity, inverted repeats, presence/absence and the
small-RNA profile corroborate, and can never decide. A locus with no structural
evidence returns `unresolved` however suggestive the rest looks.

That rule is what stops the method producing confident calls on thin evidence,
which is the first thing a hostile reviewer will probe. It lives in one function
and is tested directly. The full evidence table, the activity rules and the
confidence model are in [`../src/classify/README.md`](../src/classify/README.md).

## What comes out: loci, and genomes where a read holds one

Each candidate is a window cut from a read or contig — the hallmark hit plus
flanking sequence — not an assembled genome. For most of the survey that is
all the data supports.

Where a read is concatemeric, though, it carries a whole circular genome
several times over, and `RECOVER_GENOME` collapses those copies into one closed
sequence: a 2-3 kb CRESS virus fits a 20 kb read five or six times, a 7-8 kb
pararetrovirus twice. Sequencing error averages out across copies, so the
result is a depositable genome rather than a read fragment. Class I viruses
(100 kb and up) do not fit in a read and are not recovered this way.

This is also where the read arm pays off twice: the same molecule that proves
the virus is episomal is the molecule that carries its genome.

## Not rebuilding what exists

Caulifinder detects endogenous caulimovirid reverse transcriptase domains and is
the established tool for class VII in plants. geNomad and Cenote-Taker are the
general-purpose virus identification tools, both built for metagenomes rather
than chromosome-level eukaryotic assemblies. The pipeline extends these to the
problem they handle badly and **benchmarks against them rather than around
them**.

The claim is narrow and checkable: not that this pipeline is better, but that it
recovers class II and episomal material the others are not built to see. A panel
can verify it from `baselines.tsv`.

## The decoy library matters as much as the profile library

Plant genomes are full of sequences that trigger viral hallmark profiles:
Ty1/copia and Ty3/gypsy LTR retrotransposon reverse transcriptases are
homologous to caulimovirid RT, *Metaviridae* RT is the caulimovirids' likely
sister group, helitrons carry HUH endonucleases, and Polinton elements carry
capsid and packaging genes.

A candidate must beat its best decoy hit by a bit-score margin, set empirically
at 10 by the published recommendation. The benchmark sweeps it rather than
trusting it. See [`../src/libraries/README.md`](../src/libraries/README.md).

> **Open decision, now with a measurement.** Four models sit in both the profile
> and the decoy library (`PF00075`, `PF00078`, `PF00136`, `PF13975`). A model in
> both scores margin zero, so every candidate resting on it is rejected.
> `vscan-classify evidence` warns about this and `--fail-on-shared-models` turns
> the warning into an error.
>
> On the five-species pilot, 81,951 proteins carried a hallmark hit and the gate
> rejected 81,132 candidate loci, 75,085 of them on `RVT_1` — the host
> LTR-retroelement load, which is what the arrangement is for. Class VII
> detection did **not** collapse with it: the
> surviving 1,867 class VII candidates rest on `Caulimovir_coat_dom` (1,368) and
> `RVP` (499), neither shared. So the cost of keeping `PF00078` in both libraries
> is measured, not hypothetical, and it is paid in `RVT_1`-only loci. What it
> does to recall is still unknown, because that needs the truth set.

## The bounded sampling frame

"Compile all available DToL genome assemblies" reads as expecting too much of a
student. The pilot replaces it with a named, pre-registered subset: roughly 120
streptophyte assemblies stratified across orders, Brassicales deliberately
over-sampled, plus positive controls from lineages where endogenous element
content is known to be high. Every accession is recorded in a manifest with a
sha256 **before** anything runs, so the subset cannot drift silently. See
[`../src/manifest/README.md`](../src/manifest/README.md).

## The limit of detection does the budget work

Sequencing whole plant genomes at 15–20× to find episomal viruses spends almost
the entire budget on host DNA, and host coverage is the wrong target for a
low-abundance viral molecule. The spike-in curve replaces it with arithmetic:

```
required_depth_gb = pilot_depth_gb × lod_molecules_per_gb / expected_abundance
```

and the number of samples the money buys follows. That converts a sequencing
request from an assertion into a derivation.

## What the pilot cannot show

State these rather than waiting to be asked. It costs a short paragraph and buys
credibility.

* The truth set is biased toward well-studied systems, mostly crops and model
  species. Absence of a label is not absence of a virus, so recall is measured
  against what is known rather than what exists.
* A spike-in is cleaner than a real infection, so a simulated limit of detection
  is optimistic.
* The methylation channel is **unobtainable from deposited DToL data**, checked
  and settled: none of the five pilot species retains MM/ML base-modification
  tags, 2021 Sequel II and 2024 Revio alike, because the deposited files are
  trimmed FASTA. 5mC can therefore only come from new sequencing, which is a
  clean argument for generating it rather than a gap in the method.

## Running it

| Step | Where |
| --- | --- |
| Build the profile and decoy libraries | [`../src/libraries/`](../src/libraries/) |
| Pick the pre-registered assemblies | [`../src/manifest/`](../src/manifest/) |
| Fill the truth set | [`../data/truthset/`](../data/truthset/) |
| Run the two arms | [`../src/workflow/`](../src/workflow/) |
| Classify, benchmark, plot | [`../src/classify/`](../src/classify/) |
