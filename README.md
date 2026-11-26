# `vscan`

<p align="center">
    <img width="300" height="132" src="https://www.darwintreeoflife.org/wp-content/themes/dtol/dist/assets/gfx/dtol-logo-w.png">
</p>

`vscan` finds DNA viruses in eukaryotic genomes and raw reads, and — for each
one it finds sitting in a host genome — works out whether it is a **dead
fossil**, a **reactivatable element**, or a **live infection**.

It screens two things, and the second is the point. Published surveys screen
assemblies, but assembly curation removes non-target sequence, so an episomal
virus present in the sequenced tissue is discarded by construction. Screening
the raw Darwin Tree of Life HiFi reads can still see it.

Start with **[`docs/pilot.md`](docs/pilot.md)**.

## Layout

| Path | What is there |
| --- | --- |
| [`docs/pilot.md`](docs/pilot.md) | what the pilot is, what it reports, and what it cannot show |
| [`src/classify/`](src/classify/) | the classifier, the benchmark scorer, the limit-of-detection fit, genome recovery, the figures |
| [`src/workflow/`](src/workflow/) | the Nextflow pipeline: both arms, every tool call, the farm config |
| [`src/libraries/`](src/libraries/) | the viral profile library and the decoy library that keeps it honest |
| [`src/manifest/`](src/manifest/) | the pre-registered, stratified sampling frame |
| [`src/database/`](src/database/) | the original UniProt clustering route into a protein database |
| [`src/clstr/`](src/clstr/) | `clstr`, a small Rust crate for CD-HIT `.clstr` files |
| [`data/truthset/`](data/truthset/) | the labelled loci the benchmark is measured against |

## How a locus is classified

Evidence is contained within single HiFi reads. A 20 kb read can carry a
complete 2.7 kb circular genome several times over, or carry a viral segment
with host sequence on both sides.

**Structure** — integrated or free — is settled by two channels only: host
sequence flanking the viral segment within one read, and read circularity.
Coverage, 5mC, ORF integrity, inverted repeats, presence/absence and the
small-RNA profile corroborate and are reported, but can never decide. A locus
with no structural evidence returns `unresolved` however suggestive the rest of
the panel looks.

**Activity** — silenced or reactivatable — applies only to integrated loci.
Intact ORFs are necessary for reactivation, so a disrupted unit is a fossil
whatever else it shows. Observed replication outranks both.

## What you get out

Per candidate, a **locus**: a window cut from the read or contig, with its
evidence, its call and the reasons behind it.

Where a read is **concatemeric** it carries a complete circular genome several
times over, and `recover` collapses those copies into one closed sequence with
sequencing error averaged out — depositable, not a fragment. That works for
class II (2-3 kb) and class VII (7-8 kb), which fit inside a HiFi read. Class I
(100 kb+) does not fit and would need assembly over the candidate reads.

Full evidence table and decision rules:
[`src/classify/README.md`](src/classify/README.md).

## Quick start

```bash
# The classifier needs nothing beyond the standard library.
export PYTHONPATH=/software/team301/vscan/src/classify
python3 -m vscan_classify.cli --help

# Tests (177+ of them; plain unittest, so pytest is optional)
cd src/classify && PYTHONPATH=. python3 -m unittest discover -s tests

# Build the reference libraries
bash src/libraries/build_profiles.bash data/
bash src/libraries/build_decoys.bash   data/

# Pick the pre-registered assemblies
python3 src/manifest/build_manifest.py --target-n 120 --out-dir data/manifest

# Run the pipeline on the farm
module load nextflow/25.10.4-11177
nextflow run src/workflow/main.nf -profile farm --input samplesheet.csv
```

## Before the benchmark runs

Three things are deliberately left for a human, because guessing them would put
a wrong number in a grant application.

1. **The truth set is a template.** `data/truthset/truth_set.template.tsv` names
   its sources but every accession and citation is `TODO`. The validator exits
   non-zero until they are filled, and it reports that there are currently no
   Baltimore class I positives at all.
2. **Some library accessions are `TODO`.** Pfam has no Polinton or Maverick
   entry and no *Metaviridae*-specific RT model, so the two hardest decoys
   cannot be cited from Pfam. Without them, the class VII RT margin is not
   validated against the caulimovirids' nearest relative and the class I capsid
   marker is unguarded against its main false positive.
3. **Four models sit in both the profile and the decoy library** (`PF00075`,
   `PF00078`, `PF00136`, `PF13975`). A model in both scores margin zero, so
   every candidate resting on it is rejected — silently. That is defensible for
   a genuinely non-discriminating domain, but `PF00078` (RVT_1) is also the main
   marker for the class VII fossils that dominate the truth set.
   `vscan-classify evidence` warns about this, and `--fail-on-shared-models`
   turns it into an error.

## Provenance

`src/database/` and `src/clstr/` are the earlier route: cluster the reviewed and
unreviewed UniProt viral proteins with CD-HIT, take the largest clusters, align
them, and build profiles. That remains a valid way to generate profiles; the
curated-marker route in `src/libraries/` is what the pilot benchmarks against,
because its markers can be named in a methods section.
