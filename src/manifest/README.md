# `vscan` sampling manifest

`build_manifest.py` produces the pilot's **sampling frame**: a named, bounded,
pre-registered subset of roughly 120 streptophyte genome assemblies, stratified
across orders, with the Brassicales deliberately over-sampled, plus a positive
control set.

It exists to replace the sentence *"we will compile all available DToL genome
assemblies"*. That version is unbounded, and a reviewer read it as expecting too
much of a PhD student. This version names every genome in advance, states the
rule that chose them, and hashes the result so the subset cannot drift quietly
between writing the proposal and running the survey.

Python 3 standard library only. pandas is deliberately not used: the point of
this script is that a reviewer can read it and see exactly which rows were
chosen and why.

## Running it

```bash
cd src/manifest

# the real thing
python3 build_manifest.py --out-dir ../../data/manifest --target-n 120 --seed 20261126

# see the plan without writing anything
python3 build_manifest.py --out-dir ../../data/manifest --dry-run

# re-run offline from a saved frame snapshot
python3 build_manifest.py --out-dir ../../data/manifest \
    --cached-csv ../../data/manifest/goat_assembly_dump.csv

# check an existing manifest has not been edited since it was registered
python3 build_manifest.py --verify ../../data/manifest
```

Options: `--target-n` (default 120), `--seed` (default 20261126), `--out-dir`,
`--focal-frac` (share of the non-control budget given to Brassicales, default
0.25), `--controls-per-genus` (default 2), `--min-span` (default 2e7 bp),
`--size` (the `goat-cli --size` for the frame query, default 20000),
`--cached-csv`, `--dry-run`, `--verify`.

Outputs, in `--out-dir`:

| file | what it is |
| --- | --- |
| `manifest.tsv` | one row per selected assembly |
| `manifest.json` | the exact query, date, tool version, seed, per-stratum counts, and the sha256 of the manifest rows |
| `goat_assembly_dump.csv` | the frame snapshot the selection was made from; this is what `--cached-csv` replays |

## Where the candidates come from

One `goat-cli` query against the GoaT **assembly** index, which gives one row
per assembly and carries `assembly_id` (the GCA accession):

```
goat-cli assembly search -t Streptophyta -d -R species -a -c -s -b --size 20000 -F csv
```

Columns it returns, checked against the live API on 2026-11-26 rather than
guessed:

```
taxon_id  taxon_rank  scientific_name  assembly_id
species  genus  family  order  class  phylum  kingdom  superkingdom
assembly_level  assembly_span
busco_completeness  busco_lineage  busco_string
contig_count  contig_l50  contig_n50
scaffold_count  scaffold_l50  scaffold_n50
```

Three things about that query are deliberate.

**`-R species`, not `-R family`.** `-R` shows "all ranks up to the given rank",
so `species` also yields the `species` and `genus` columns. Both matter: about
9% of plant assembly rows sit at subspecies, varietas or forma rank, and without
a `species` column two subspecies of one plant would be drawn as two independent
samples (*Oryza sativa* Japonica Group and *Oryza sativa* aus subgroup were
exactly that in an early run). `genus` lets the positive-control lineages be
matched on the real taxonomy instead of by splitting the name string.

**`--size 20000`.** The default is 50, which would silently give a 50-row stub.
goat-cli warns on stderr when `--size` truncated the result set; the script
treats that warning as a **hard error**, because a silently shrinking frame is
exactly the kind of drift the hash exists to catch.

**No server-side `-e` filter.** Every filter is applied in python instead, so
the saved CSV dump is the complete frame and `--cached-csv` reproduces the whole
selection including the filtering step. Two notes if you ever do want to filter
server-side: `-e 'assembly_level = chromosome,complete genome'` works, but the
ordered-keyword form `-e 'assembly_level >= chromosome'` returns **HTTP 500**
from the GoaT API on the *assembly* index — it works on the taxon index, so the
quirk is index-specific. A GoaT API issue worth filing.

## Eligibility, then de-duplication

A row is eligible if it has an assembly accession, its `assembly_level` is
`Chromosome` or `Complete Genome`, its `order` and `species` are known, and its
`assembly_span` is at least `--min-span` (2e7 bp, which drops organelle-only and
fragment submissions carrying a plant taxid).

Contig- and scaffold-level drafts are excluded from the main strata on purpose.
The project's question is whether a viral sequence is a dead fossil, a
reactivatable integrated element or a live episomal infection, and the flanking
host context is what answers that — a fragmented draft cannot.

Eligible rows are then collapsed to **one assembly per species binomial**,
keeping the best by level, then scaffold N50, then contig N50, then BUSCO
completeness, then accession lexicographically. Without this, a species with
eight submitted assemblies would get eight chances of being drawn and the
sample would be a sample of submissions rather than of plants. That quality
ordering is used *only* to choose between assemblies of the same species, never
between species.

## The stratification rule

In full, in the order it is applied:

1. **Positive controls come off the top.** Up to `--controls-per-genus` species
   are reserved from each control genus. A survey with no positive control is
   not evidence.
2. **Brassicales next, over-sampled.** `--focal-frac` (default 0.25) of the
   remaining budget goes to Brassicales, and *within* Brassicales the slots are
   sub-stratified across **families** by the rule in step 3. The sub-stratifying
   is the point: without it Brassicaceae would take the whole focal share and
   the Brassicaceae-versus-rest contrast the hypothesis needs would not be
   sampled at all. One of the project's three hypotheses is specifically about
   whether the apparent sparsity of the Brassicaceae DNA virome is a detection
   artefact, which cannot be tested on a proportional share.
3. **Every other order** gets slots by largest remainder (Hare quota) on
   `sqrt(n_eligible_species)`. The square root is the whole of the compression:
   it stops Poales and Fabales, which have an order of magnitude more assemblies
   than most orders, from swallowing the sample, while still giving
   better-sampled orders more slots than one-genome orders. Every allocation is
   capped at the number of eligible species in that stratum, and slots that
   cannot be used are redistributed by re-running the same rule until the budget
   is spent or every stratum is capped.
4. **Ties and leftovers are deterministic.** Largest fractional remainder wins;
   equal remainders are broken by stratum name ascending, so the result never
   depends on dictionary ordering. If there are more orders than slots, the
   orders that get the single slot are those with the most eligible species, and
   the plan **records how many orders got nothing** — a real limitation of a
   120-genome frame, not something to hide.
5. **Within a stratum, species are drawn at random.** The candidates are sorted
   by species name (so the CSV's own row order cannot influence anything) and
   then shuffled with `random.Random(f"{seed}:{stratum}")`. Deriving the seed
   from the stratum name as well as `--seed` means changing one stratum's size
   does not reshuffle every other stratum.

Nothing in the rule looks at assembly quality, genome size, or any virus result.
Quality is a **filter applied before the draw**, not a criterion within it — a
seeded random draw from a quality-filtered pool is defensible against
cherry-picking in a way that "we picked the best 120" is not.

### What it actually produced

A live run on 2026-11-26 with the defaults (`--target-n 120 --seed 20261126`,
goat-cli 0.3.0):

```
frame                 9748 assembly rows
eligible species      2247  (chromosome / complete genome, span >= 2e7)
selected              120

positive controls       8   Musa 2, Nicotiana 2, Oryza 2, Petunia 2
Brassicales (focal)    28   Brassicaceae 23 of 90 eligible, plus Caricaceae 2,
                            Akaniaceae 1, Cleomaceae 1, Resedaceae 1
other orders           84   across 57 orders; largest shares Poales 4,
                            Asterales 3, Caryophyllales 3, Fabales 3,
                            Lamiales 3, Rosales 3
orders with no slot    40
```

Brassicales is 23% of the manifest (28 of 120) drawn from 4.2% of the eligible
species (95 of 2247) — that is the over-sampling, and it is visible in the
printed plan and in `manifest.json` rather than buried.

## Positive controls

Lineages where endogenous viral element content is known to be high, so that if
the screen does not find EVEs here, the screen is broken — a far cheaper thing
to discover than a false negative spread over 120 genomes.

| genus | known element |
| --- | --- |
| *Musa* | endogenous banana streak virus (eBSV) |
| *Nicotiana* | endogenous pararetroviruses and geminivirus-related DNA |
| *Petunia* | endogenous petunia vein clearing virus (ePVCV) |
| *Oryza* | endogenous rice tungro bacilliform virus (eRTBV) |

Genus names only — taxids are resolved from the GoaT rows at run time, so there
is no hard-coded identifier anywhere in the script.

**The citations are `TODO`.** Each element above is well known, but the
reference for it must be added by a human before this goes into a grant
application, and the same goes for any claim about florendovirus-style
EVEs being widespread across angiosperms. The `selection_reason` column in
`manifest.tsv` carries the `citation TODO` marker so it cannot be forgotten.

Controls are drawn with a relaxed level filter (`Scaffold` is allowed as well),
because a good scaffold-level assembly of a lineage with documented EVEs is
worth more than no control at all. A control species is then excluded from its
order's share, so it is not counted twice.

## Re-running offline

Every run without `--cached-csv` writes `goat_assembly_dump.csv` next to the
manifest. That file **is** the frame the selection was made from. Replaying it
reproduces the manifest byte for byte:

```bash
python3 build_manifest.py --out-dir replay --cached-csv path/to/goat_assembly_dump.csv
diff path/to/manifest.tsv replay/manifest.tsv     # no output
```

This was checked: the live run and the cached replay produce identical
`manifest.tsv` and the same `manifest_rows_sha256`. Changing `--seed` changes
the hash, as it should.

Keep the dump. GoaT grows continuously — about 9,700 streptophyte assembly rows
on 2026-11-26 — so the same command next month draws from a bigger frame and
gives a different 120. The dump is what makes the pilot's subset a fixed object
rather than a moving target.

## Why the manifest hash exists

`manifest.json` carries `manifest_rows_sha256`, defined precisely so it can be
recomputed independently: the sha256 of the `manifest.tsv` **data rows** (header
excluded), each row being the `manifest_columns` values joined by a single tab,
rows joined by a single newline in file order, UTF-8, no trailing newline.

The row order is itself deterministic — stratum, then species, then accession —
because a hash over rows in a nondeterministic order would be worthless.

`--verify OUT_DIR` recomputes it and exits non-zero on a mismatch. That is the
whole mechanism: the hash goes in the proposal, and anyone can check afterwards
that the 120 genomes screened are the 120 genomes registered. Adding, removing
or editing a single row changes the hash. The subset cannot drift silently.

## Compute cost per genome

The project needs *"the full survey is n core-hours"* **evidenced rather than
asserted**, so the manifest carries the columns for it from the start:

| column | filled by |
| --- | --- |
| `runtime_core_hours` | the pipeline's own LSF accounting after the pilot runs |
| `peak_rss_gb` | the same |
| `runtime_source` | which accounting run the numbers came from |

They are `NA` in the registered manifest. They are joined in on
**`assembly_accession`**, which is the join key, from `bjstat` / `bacct` CPU time
and MAXMEM per job rather than estimated by hand. Filling them changes the hash
**by design** — the registered version is the one whose hash is in
`manifest.json`, and the run-time-annotated version is a derived file. Keep both.

Scaling the pilot's per-genome cost to the full survey is then arithmetic over a
column of measured numbers, which is what a reviewer asked for.

## `manifest.tsv` columns

```
assembly_accession   species   taxon_name   taxid   order   family   genus
assembly_level   assembly_span   scaffold_n50   contig_n50   busco_completeness
stratum   selection_reason
runtime_core_hours   peak_rss_gb   runtime_source
```

`stratum` is one of `positive_control`, `focal:Brassicales:<family>` or
`order:<order>`. `selection_reason` is a sentence naming the stratum, how many
of how many eligible species were drawn, and the seed — so a single row explains
its own presence without reference to anything else.
