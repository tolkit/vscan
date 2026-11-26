# The benchmark truth set

The pilot's output is not a list of new viruses. It is a precision-recall table,
a limit-of-detection curve and one annotated read. This directory holds the
labelled loci those numbers are measured against.

Everything here is already published, so building it is **curation, not
experiment**. Aim for a few hundred rows.

## Building it

```bash
export PYTHONPATH=/software/team301/vscan/src/classify
python3 -m vscan_classify.cli truthset template --out truth_set.tsv
# ... fill every TODO ...
python3 -m vscan_classify.cli truthset validate truth_set.tsv
```

`truth_set.template.tsv` in this directory is that template, already generated.
Copy it to `truth_set.tsv` and fill it in; the template itself stays as the
reference.

The validator **exits non-zero while any required field is still `TODO`**. That
is deliberate. A half-filled truth set scores perfectly well and means nothing,
and the precision figure it produces would go into a grant application.

## The four kinds of row

| Label | Source | Role in the benchmark |
| --- | --- | --- |
| `integrated_reactivatable` | endogenous banana streak viruses in *Musa balbisiana*, where the infective alleles are characterised | the only well-described positive controls for the reactivatable class |
| `integrated_silenced` | endogenous caulimovirid loci from the published tracheophyte host-range survey | bulk positives for the fossil class, already placed phylogenetically |
| `episomal` | ICTV exemplar genomes for *Caulimovirus*, *Begomovirus*, *Nanovirus*, *Mastrevirus*, spiked into host reads | no natural episomal positive has known ground truth, so these are spiked |
| `decoy` | Ty1/copia and Ty3/gypsy RT, *Metaviridae* RT, helitron HUH endonucleases, Polinton capsid and packaging genes | the specificity test |

*Metaviridae* RT is the hardest decoy, being the caulimovirids' likely sister
group. If specificity fails anywhere it fails there, so report the measured
false-positive rate against that family separately from the rest.

## Two gaps to settle before the benchmark runs

**No class I positives.** The profile library covers Baltimore class I — major
capsid protein, DNA polymerase B, A32 packaging ATPase, VLTF3 — but the truth
set as originally specified has no class I rows, so recall for that class cannot
be measured at all. The published survey of endogenous dsDNA element
accumulation across eukaryotic assemblies is the obvious source: it reported
element content above 12% in some bivalves, insects and corals against under 1%
in green plants, so positives exist. The validator emits a warning naming any
Baltimore class with no rows.

**Reactivatable positives are scarce.** Characterised replication-competent
endogenous elements are rare enough that this class may stay below the ten rows
the validator warns at. If it does, say so in the methods rather than quoting a
precision figure from single digits.

## Columns

| Column | Required for | Notes |
| --- | --- | --- |
| `locus_id` | every row | must match the `locus_id` the pipeline emits, which is `{sample_id}:{orf_id}` |
| `label` | every row | one of the four above |
| `accession` | the three scored classes | leave `TODO` rather than guessing |
| `baltimore_class` | the three scored classes | `I`, `II` or `VII` |
| `decoy_family` | decoy rows | e.g. `metaviridae_rt`, matching `src/libraries/spec/decoys.tsv` |
| `source`, `citation` | every row | what the label rests on; the validator refuses an empty or `TODO` citation |
| `seq_id`, `start`, `end` | rows with a named sequence | coordinates become required once `seq_id` is set, since a locus without a span cannot be joined to a coverage or methylation call |
| `species`, `taxid`, `curator`, `date_added`, `notes` | none | `TODO` here is a warning, not an error |

## What the truth set cannot show

State these in the application rather than waiting to be asked:

* It is biased toward well-studied systems, mostly crops and model species.
* Absence of a label is not absence of a virus, so recall is measured against
  what is known rather than what exists.
* The episomal rows are spiked, and a spike-in is cleaner than a real infection,
  so the limit of detection derived from them is optimistic.
