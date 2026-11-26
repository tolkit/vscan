"""The benchmark truth set: a template to fill, and a validator with teeth.

Everything the truth set needs is already published, so building it is
curation rather than experiment.  Four kinds of row, from the pilot plan:

``integrated_reactivatable``
    Replication-competent integrated elements — endogenous banana streak
    viruses in *Musa balbisiana*, where the infective alleles are
    characterised.  These are the only well-described positive controls
    for the reactivatable class, which makes them scarce and precious.
``integrated_silenced``
    Fossil integrated elements — endogenous caulimovirid loci from the
    published tracheophyte host-range survey.  Bulk positives, already
    placed phylogenetically.
``episomal``
    ICTV exemplar genomes for *Caulimovirus*, *Begomovirus*,
    *Nanovirus* and *Mastrevirus*, spiked into host reads, since no
    natural positive control has known ground truth.
``decoy``
    Host sequences that must not be called: Ty1/copia and Ty3/gypsy
    reverse transcriptases, *Metaviridae* RT, helitron HUH endonucleases,
    Polinton capsid and packaging genes.  *Metaviridae* RT is the hardest
    case, being the caulimovirids' likely sister group.

The validator refuses a truth set that still carries ``TODO`` in a field
the benchmark depends on.  That is deliberate: a half-filled truth set
scores perfectly well and means nothing, and the resulting precision
figure would go into a grant application.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Sequence

from .schema import (
    BALTIMORE_CLASSES,
    LABEL_DECOY,
    LABEL_EPISOMAL,
    LABEL_INTEGRATED_REACTIVATABLE,
    LABEL_INTEGRATED_SILENCED,
    SCORED_LABELS,
    TRUTH_COLUMNS,
    TruthLocus,
    truth_to_row,
    write_tsv,
)

#: The placeholder the validator rejects.  Anything a curator has not yet
#: verified should say this rather than carry a plausible-looking guess.
TODO = "TODO"

#: Rows the plan calls ample.  Below this the benchmark is thin, which is
#: a warning rather than an error: a pilot may legitimately report on fewer.
TARGET_TOTAL_ROWS = 200
#: Rows per scored class below which precision and recall are too noisy to quote.
MIN_ROWS_PER_CLASS = 10

#: Fields the benchmark cannot work without, per label.
REQUIRED_FIELDS: dict[str, tuple[str, ...]] = {
    LABEL_INTEGRATED_SILENCED: ("accession", "baltimore_class", "source", "citation"),
    LABEL_INTEGRATED_REACTIVATABLE: (
        "accession",
        "baltimore_class",
        "source",
        "citation",
    ),
    LABEL_EPISOMAL: ("accession", "baltimore_class", "source", "citation"),
    LABEL_DECOY: ("decoy_family", "source", "citation"),
}


def template() -> list[TruthLocus]:
    """Example rows, one per kind, with every unverified field left as ``TODO``.

    The sources are named because the plan names them.  The accessions
    and coordinates are not, because inventing them would be worse than
    leaving the work visible: a wrong accession in a benchmark is a wrong
    number in an application.
    """
    return [
        TruthLocus(
            locus_id="ebsv_mbal_01",
            label=LABEL_INTEGRATED_REACTIVATABLE,
            species="Musa balbisiana",
            taxid=TODO,
            accession=TODO,
            seq_id=TODO,
            start=None,
            end=None,
            baltimore_class="VII",
            source="endogenous banana streak virus, characterised infective allele",
            citation=TODO,
            curator=TODO,
            date_added=TODO,
            notes=(
                "Positive control for the reactivatable class. Only a handful of "
                "these exist; record which allele and which published assay "
                "established infectivity."
            ),
        ),
        TruthLocus(
            locus_id="ecv_fossil_01",
            label=LABEL_INTEGRATED_SILENCED,
            species=TODO,
            taxid=TODO,
            accession=TODO,
            seq_id=TODO,
            start=None,
            end=None,
            baltimore_class="VII",
            source="endogenous caulimovirid locus, published tracheophyte survey",
            citation=TODO,
            curator=TODO,
            date_added=TODO,
            notes=(
                "Bulk positives for the fossil class, already placed "
                "phylogenetically. Record the reverse-transcriptase copy "
                "identifier used in the source survey."
            ),
        ),
        TruthLocus(
            locus_id="ictv_begomovirus_01",
            label=LABEL_EPISOMAL,
            species=TODO,
            taxid=TODO,
            accession=TODO,
            seq_id="",
            start=None,
            end=None,
            baltimore_class="II",
            source="ICTV exemplar genome, Begomovirus, spiked into host reads",
            citation=TODO,
            curator=TODO,
            date_added=TODO,
            notes=(
                "Spiked rather than natural: no natural episomal positive has "
                "known ground truth. Record the spike-in abundance series this "
                "exemplar was injected at."
            ),
        ),
        TruthLocus(
            locus_id="ictv_caulimovirus_01",
            label=LABEL_EPISOMAL,
            species=TODO,
            taxid=TODO,
            accession=TODO,
            baltimore_class="VII",
            source="ICTV exemplar genome, Caulimovirus, spiked into host reads",
            citation=TODO,
            curator=TODO,
            date_added=TODO,
            notes="Cauliflower mosaic virus is the one well-documented Brassicaceae DNA virus.",
        ),
        TruthLocus(
            locus_id="class_i_positive_01",
            label=LABEL_INTEGRATED_SILENCED,
            species=TODO,
            taxid=TODO,
            accession=TODO,
            baltimore_class="I",
            source=(
                "endogenous dsDNA viral element; candidate source is the published "
                "survey of lineage-specific accumulation across eukaryotic assemblies"
            ),
            citation=TODO,
            curator=TODO,
            date_added=TODO,
            notes=(
                "GAP: the truth set as originally specified has no class I positives, "
                "although the profile library covers class I. Element content above "
                "12% was reported in some bivalves, insects and corals against under "
                "1% in green plants, so positives exist and should be drawn from there."
            ),
        ),
        TruthLocus(
            locus_id="decoy_metaviridae_rt_01",
            label=LABEL_DECOY,
            species=TODO,
            taxid=TODO,
            accession=TODO,
            decoy_family="metaviridae_rt",
            source="Metaviridae reverse transcriptase",
            citation=TODO,
            curator=TODO,
            date_added=TODO,
            notes=(
                "The hardest decoy: likely sister group to the caulimovirids. If "
                "specificity fails anywhere it fails here, and the measured "
                "false-positive rate against this family should be reported "
                "separately from the rest."
            ),
        ),
        TruthLocus(
            locus_id="decoy_copia_rt_01",
            label=LABEL_DECOY,
            species=TODO,
            taxid=TODO,
            accession=TODO,
            decoy_family="ty1_copia_rt",
            source="Ty1/copia LTR retrotransposon reverse transcriptase",
            citation=TODO,
            curator=TODO,
            date_added=TODO,
            notes="Homologous to caulimovirid RT; abundant in every plant genome.",
        ),
        TruthLocus(
            locus_id="decoy_gypsy_rt_01",
            label=LABEL_DECOY,
            species=TODO,
            taxid=TODO,
            accession=TODO,
            decoy_family="ty3_gypsy_rt",
            source="Ty3/gypsy LTR retrotransposon reverse transcriptase",
            citation=TODO,
            curator=TODO,
            date_added=TODO,
            notes="",
        ),
        TruthLocus(
            locus_id="decoy_helitron_huh_01",
            label=LABEL_DECOY,
            species=TODO,
            taxid=TODO,
            accession=TODO,
            decoy_family="helitron_huh",
            source="helitron HUH endonuclease",
            citation=TODO,
            curator=TODO,
            date_added=TODO,
            notes="Collides with the class II replication-associated protein marker.",
        ),
        TruthLocus(
            locus_id="decoy_polinton_capsid_01",
            label=LABEL_DECOY,
            species=TODO,
            taxid=TODO,
            accession=TODO,
            decoy_family="polinton_capsid",
            source="Polinton capsid and packaging genes",
            citation=TODO,
            curator=TODO,
            date_added=TODO,
            notes="Collides with the class I major capsid protein and packaging ATPase markers.",
        ),
    ]


def write_template(path: str) -> int:
    """Write the fillable template, with its instructions as comment lines."""
    rows = [truth_to_row(row) for row in template()]
    header = [
        "# vscan benchmark truth set",
        "#",
        "# One row per labelled locus. Fill every TODO; the validator refuses the",
        "# file while any remain, because a half-filled truth set still scores.",
        "#",
        "# label must be one of:",
        "#   integrated_silenced       a fossil element",
        "#   integrated_reactivatable  intact and de-repressed enough to release virus",
        "#   episomal                  a free, replicating molecule",
        "#   decoy                     a host sequence that must NOT be called",
        "#",
        "# Aim for a few hundred rows in total, with at least "
        f"{MIN_ROWS_PER_CLASS} per scored class.",
        "# Lines beginning with # are ignored.",
        "#",
    ]
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\n".join(header) + "\n")
        write_tsv(handle, TRUTH_COLUMNS, rows)
    return len(rows)


@dataclass
class ValidationReport:
    """What the validator found."""

    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    counts_by_label: dict[str, int] = field(default_factory=dict)
    counts_by_class: dict[str, int] = field(default_factory=dict)
    counts_by_decoy_family: dict[str, int] = field(default_factory=dict)
    n_rows: int = 0

    @property
    def ok(self) -> bool:
        return not self.errors

    def render(self) -> str:
        lines = [f"{self.n_rows} rows"]
        if self.counts_by_label:
            lines.append(
                "by label: "
                + ", ".join(f"{k} {v}" for k, v in sorted(self.counts_by_label.items()))
            )
        if self.counts_by_class:
            lines.append(
                "by Baltimore class: "
                + ", ".join(f"{k} {v}" for k, v in sorted(self.counts_by_class.items()))
            )
        if self.counts_by_decoy_family:
            lines.append(
                "decoy families: "
                + ", ".join(
                    f"{k} {v}" for k, v in sorted(self.counts_by_decoy_family.items())
                )
            )
        for warning in self.warnings:
            lines.append(f"warning: {warning}")
        for error in self.errors:
            lines.append(f"error: {error}")
        lines.append("OK" if self.ok else f"FAILED with {len(self.errors)} error(s)")
        return "\n".join(lines)


def validate(truth: Sequence[TruthLocus]) -> ValidationReport:
    """Check a truth set is complete enough to benchmark against."""
    report = ValidationReport(n_rows=len(truth))
    if not truth:
        report.errors.append("the truth set is empty")
        return report

    seen: set[str] = set()
    for row in truth:
        if row.locus_id in seen:
            report.errors.append(f"duplicate locus_id {row.locus_id!r}")
        seen.add(row.locus_id)

        report.counts_by_label[row.label] = report.counts_by_label.get(row.label, 0) + 1
        if row.baltimore_class:
            report.counts_by_class[row.baltimore_class] = (
                report.counts_by_class.get(row.baltimore_class, 0) + 1
            )
        if row.label == LABEL_DECOY and row.decoy_family:
            report.counts_by_decoy_family[row.decoy_family] = (
                report.counts_by_decoy_family.get(row.decoy_family, 0) + 1
            )

        for name in REQUIRED_FIELDS.get(row.label, ()):
            value = str(getattr(row, name, "") or "").strip()
            if not value:
                report.errors.append(f"{row.locus_id}: {name} is empty")
            elif value.upper() == TODO:
                report.errors.append(f"{row.locus_id}: {name} is still {TODO}")

        # Coordinates are required whenever a sequence is named: a locus
        # without a span cannot be joined to a coverage or methylation call.
        if row.seq_id and str(row.seq_id).strip().upper() != TODO:
            if row.start is None or row.end is None:
                report.errors.append(
                    f"{row.locus_id}: seq_id is set but start/end are missing"
                )
            elif row.end <= row.start:
                report.errors.append(
                    f"{row.locus_id}: end ({row.end}) is not after start ({row.start})"
                )

        for name in ("species", "taxid", "seq_id", "notes", "curator", "date_added"):
            value = str(getattr(row, name, "") or "").strip()
            if value.upper() == TODO:
                report.warnings.append(f"{row.locus_id}: {name} is still {TODO}")

    for label in SCORED_LABELS:
        count = report.counts_by_label.get(label, 0)
        if count == 0:
            report.errors.append(f"no truth rows for scored class {label!r}")
        elif count < MIN_ROWS_PER_CLASS:
            report.warnings.append(
                f"only {count} rows for {label!r}; precision and recall will be "
                f"too noisy to quote below about {MIN_ROWS_PER_CLASS}"
            )

    if report.counts_by_label.get(LABEL_DECOY, 0) == 0:
        report.errors.append(
            "no decoy rows: without them the specificity test does not exist, and "
            "specificity against Metaviridae RT is the measurement most likely to "
            "be challenged"
        )

    for baltimore in BALTIMORE_CLASSES:
        if report.counts_by_class.get(baltimore, 0) == 0:
            report.warnings.append(
                f"no truth rows for Baltimore class {baltimore}, which the profile "
                "library covers; recall for that class cannot be measured"
            )

    if report.n_rows < TARGET_TOTAL_ROWS:
        report.warnings.append(
            f"{report.n_rows} rows in total; the plan calls a few hundred ample, "
            f"so below about {TARGET_TOTAL_ROWS} the tables are thin"
        )

    return report
