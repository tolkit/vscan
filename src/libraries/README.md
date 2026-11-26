# `vscan` reference libraries

Two libraries have to exist before the pipeline can run, and the second one
matters as much as the first.

1. **The profile library** — viral hallmark domains, split into three
   sub-libraries because the three virus groups we care about share no hallmark
   gene at all.
2. **The decoy library** — host sequences that trigger those same profiles.
   Plant genomes are full of them, and without this library a screen of 120
   plant genomes reports thousands of "novel viruses" that are all host mobile
   elements.

Everything biological lives in `spec/*.tsv`. The two build scripts are only the
machinery that turns those declarations into pressed HMM databases; if a marker
is wrong, fix the TSV, not the script.

## Layout

```
src/libraries/
  spec/class_vii.tsv     class VII, pararetroviruses (caulimovirids)
  spec/class_ii.tsv      class II, ssDNA / CRESS
  spec/class_i.tsv       class I, large dsDNA (NCLDV)
  spec/decoys.tsv        host sequences that collide with the above
  spec/seqs/*.fasta      optional: curated protein sets for markers with no
                         profile anywhere; aligned by mafft at build time
  spec/aln/*.afa         optional: the same, already aligned
  build_profiles.bash    builds the three sub-libraries
  build_decoys.bash      builds the decoy library and writes the margin config
```

Each spec file has one row per marker:

| column | meaning |
| --- | --- |
| `marker_id` | stable id; also the HMM name for vscan-native models, so a hit in a tblout joins straight back to this row |
| `baltimore_class` | `I`, `II`, `VII` or `decoy` |
| `marker_name` | human name of the domain |
| `role` | what the marker is diagnostic of |
| `source` | `pfam` \| `interpro` \| `vogdb` \| `rvdb` \| `ictv` |
| `source_accession` | the accession, or `TODO` |
| `required` | `yes` if a hit on this marker alone can raise a candidate |
| `notes` | provenance, collisions, and what a human still has to do |

Files named in `spec/seqs/` are build **inputs**, not outputs — but note the
repo `.gitignore` excludes `*.fasta`, so those sets live somewhere durable and
are referenced here, not committed. The pressed libraries under
`$OUTDIR/libraries/` are build products and are not committed either.

## Why three sub-libraries

- **Class VII (pararetroviruses, e.g. caulimovirids):** reverse transcriptase
  and RNase H, coat protein, aspartic protease.
- **Class II (ssDNA, CRESS):** the replication-associated protein (Rep), with
  its HUH endonuclease and SF3 helicase domains, and the capsid protein.
- **Class I (large dsDNA):** the established marker set — major capsid protein,
  DNA polymerase B, A32 packaging ATPase, VLTF3.

One pooled library would be wrong. Scoring a contig against all three at once
makes the class VII RT models compete with the class I polymerase models for
the same alignment, and the per-class thresholds stop meaning anything.

## Building

Both scripts take the output directory as `$1`, like the scripts in
`src/database/`, and share `$OUTDIR/libraries/sources/` so Pfam is downloaded
only once. Both are idempotent: a re-run skips any download, alignment or
model build whose output already exists, so a failed build is cheap to resume.
Both fail loudly — a missing tool exits 127 with the `module load` line to run,
a missing argument or spec file exits 2, and an empty library is an error
rather than a silently empty `hmmpress`.

```bash
source /etc/profile.d/modules.sh
module load hmmer/3.4--hdbdd923_1 mafft/7.525--h031d066_1

cd src/libraries
bash build_profiles.bash ../../data
bash build_decoys.bash   ../../data
```

Pfam-A is ~660 MB compressed and the whole build is I/O-bound, so on the farm
send it to a job rather than running it on a head node:

```bash
j=$(bq -m 16G -n 4 -t 4h -J vscan_libs \
      -l 'hmmer/3.4--hdbdd923_1 mafft/7.525--h031d066_1' \
      -- bash -c 'cd /software/team301/vscan/src/libraries &&
                  bash build_profiles.bash /path/to/data &&
                  bash build_decoys.bash   /path/to/data')
bdone "$j"
```

Outputs:

```
$OUTDIR/libraries/profiles/class_{i,ii,vii}.hmm      + .h3{f,i,m,p} + .manifest.tsv
$OUTDIR/libraries/decoys/decoys.hmm                  + .h3{f,i,m,p} + .manifest.tsv
$OUTDIR/libraries/decoy_margin.conf                  the margin rule, in one place
$OUTDIR/libraries/profiles_todo.tsv                  markers still unfilled
$OUTDIR/libraries/decoys_todo.tsv
$OUTDIR/libraries/logs/                              per-build log, incl. Pfam release
```

The Pfam release string is written into the build log on every run. Record it
with any result: a library is not reproducible without it.

## The bit-score margin rule

> A candidate must beat its best hit in the decoy library by a bit-score margin
> of at least **10 bits** over the same query region. Below the margin the locus
> is called host — retrotransposon, Helitron or Polinton — not virus.

This exists because the collisions are not incidental, they are homology:

| viral marker | collides with | why |
| --- | --- | --- |
| class VII RT (`PF00078`) | Ty1/copia and Ty3/gypsy RT, *Metaviridae* RT | the **same Pfam model** matches virus and host element; Pfam alone cannot separate them |
| class VII coat (`PF22909`) | copia gag, PEG10 capsid | the caulimovirid coat is gag-derived |
| class II Rep HUH (`PF00799`, `PF02407`) | Helitron and Replitron HUH endonucleases | shared HUH nuclease fold |
| class I MCP (`PF04451`) | Polinton major capsid protein | shared double jelly-roll capsid |
| class I A32 ATPase (`PF04665`) | Polinton packaging ATPase | shared FtsK-HerA ATPase |
| class I pol B (`PF00136`) | the host's own alpha/delta/epsilon polymerases | shared B-family polymerase |

Several accessions therefore appear in **both** a class spec and `decoys.tsv`
on purpose. They are scored against the candidate from both sides and the
margin decides.

**10 bits is the published recommendation** in *"A tale of caution: how
endogenous viral elements affect virus discovery in transcriptomic data"*
(Virus Evolution). It is a starting value, not a constant of nature: the
benchmark **sweeps** the margin and reports the ROC rather than trusting 10.
Nothing in the pipeline hard-codes it — `build_decoys.bash` writes
`$OUTDIR/libraries/decoy_margin.conf`, and the scan step and the benchmark both
read it from there. Sweep with:

```bash
for M in 0 5 10 15 20 30; do DECOY_MARGIN_BITS=$M bash build_decoys.bash ../../data; done
```

There are also two **positive discriminators** worth using alongside the
margin, because they argue for the host side rather than merely failing to
argue for the virus side:

- an integrase core domain (`PF00665`, `rve`) next to an RT hit says LTR
  retrotransposon, because caulimovirids have no integrase;
- an `rve` domain next to a major capsid hit says Polinton, not NCLDV.

## Accessions: what is filled, and what is `TODO`

Every `source_accession` below was checked against the live InterPro/Pfam API on
2026-11-26. Nothing was filled from memory. A wrong Pfam accession in a grant
application is worse than a blank, so anything unverified is `TODO`.

### Filled (28 distinct Pfam accessions, 2 InterPro entries)

Class VII: `PF00078` RVT_1, `PF00075` RNase_H, `PF00077` RVP, `PF13975`
gag-asp_proteas, `PF22909` Caulimovirus coat protein conserved domain,
`PF03310` Cauli_DNA-bind.

Class II: `IPR049912` CRESS-DNA Rep endonuclease domain (covers `PF00799`
Geminivirus Rep catalytic domain and `PF02407` Viral_Rep), `IPR014015` /
PROSITE `PS51206` Superfamily 3 helicase of DNA viruses, `PF08283` Gemini_AL1_M,
`PF00844` Gemini_coat, `PF02443` Circovirus capsid protein, `PF04660`
Nanovirus_coat.

Class I: `PF04451` Capsid_NCLDV, `PF00136` DNA_pol_B, `PF03104`
DNA_pol_B_exo1, `PF04665` Pox_A32, `PF04947` Pox_VLTF3, `PF54500` NCLDV AEP
primase, `PF25663` NCLDV minor capsid P6.

Decoys: `PF07727` RVT_2, `PF14223` and `PF14244` copia gag, `PF04195` and
`PF07253` gypsy, `PF00665` rve, `PF03732` PEG10_N-capsid, `PF14214`
Helitron_like_N, `PF21859` Replitron_HUH, plus `PF00078`, `PF00075`, `PF00136`
and `PF13975` re-used as decoys.

Two of these deserve a second look by a human even though they verified
cleanly: `PF22909` and `PF54500` are recent entries not yet integrated into an
InterPro entry, and `PF54500` has an unusually high accession number — confirm
both are present in whatever Pfam release the build actually downloads. The
build already warns, by accession, about anything in a spec that the downloaded
release does not contain.

### `TODO` — needs a human before this goes in a grant application

14 markers. The reason is given in each row's `notes`; the short version:

| marker | why it is blank |
| --- | --- |
| `vii_movement_protein` | no Pfam accession confirmed; a Pfam text search for "caulimovirus" returns only `PF03310` and `PF22909` |
| `vii_translation_transactivator` | ORF VI / viroplasmin, not confirmed in Pfam; build from ICTV exemplars instead |
| `ii_capsid_cress_broad` | VOG group ids are release-specific and must be chosen from the release that is actually downloaded |
| `i_vogdb_ncldv` | same |
| `vii_vogdb_caulimoviridae` | same |
| `vii_rvdb_pararetro`, `ii_rvdb_cress`, `i_rvdb_ncldv` | RVDB-prot cluster ids change every release; fill after download and pin the release |
| `vii_ictv_exemplars`, `ii_ictv_exemplars`, `i_ictv_exemplars` | exemplar accessions must come from the current ICTV Virus Metadata Resource, not from memory |
| `decoy_metaviridae_rt` | **the important one** — see below |
| `decoy_polinton_capsid`, `decoy_polinton_atpase` | Pfam has no Polinton or Maverick entry at all (text search for either returns nothing), so there is no accession to cite; build from a published Polinton protein set or Repbase |

The download URLs for VOGDB, RVDB-prot and the ICTV VMR are likewise `TODO`
variables at the top of `build_profiles.bash`. They were not pinned because they
could not be verified, and a URL that silently 404s into an empty library is
worse than an obvious gap. Set them and the fetch blocks start working; until
then both scripts warn loudly and build from Pfam only. The Pfam URLs
(`https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/...`) **were**
verified.

### Two gaps that change what the results mean

`build_decoys.bash` calls these out by name at the end of every run rather than
letting them slide:

- **No *Metaviridae* RT decoy.** *Metaviridae* are the caulimovirids' likely
  sister group, so their RT is the nearest non-target neighbour in the tree and
  the hardest decoy case there is. Pfam has no *Metaviridae*-specific model —
  `PF00078` covers metaviruses, caulimovirids and gypsy elements alike. Until a
  model is built from ICTV *Metaviridae* exemplar RTs (drop them in
  `spec/seqs/decoy_metaviridae_rt.fasta` and the build will align and build it),
  the class VII RT margin has **not** been validated against its closest
  relative, and any class VII result must be reported with that caveat.
- **No Polinton capsid or ATPase decoy.** The class I MCP marker is the one most
  likely to be a Polinton, and there is no Pfam entry to fetch.

## Adding a marker that has no profile anywhere

Drop a curated protein set in either place, named for its `marker_id`:

```
spec/seqs/<marker_id>.fasta    unaligned -> mafft --auto -> hmmbuild
spec/aln/<marker_id>.afa       already aligned -> hmmbuild
```

`build_profiles.bash` and `build_decoys.bash` both pick these up, build one HMM
per file named after the `marker_id`, and add it to whichever library has that
`marker_id` in its spec. mafft runs with `TMPDIR` node-local, because mafft with
its temp files on Lustre is roughly 30x slower.
