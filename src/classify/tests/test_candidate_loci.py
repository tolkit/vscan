"""Tests for the workflow's candidate_loci.py.

The script lives in src/workflow/bin because Nextflow puts that directory on
the PATH of every task, so it is not an importable package.  It is loaded here
by path to keep one test command for the whole repository: the specificity
gate it now applies decides what the expensive structural channels are spent
on, and it had no tests at all before.
"""

import importlib.util
import os
import tempfile
import textwrap
import unittest

_SCRIPT = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
    "workflow",
    "bin",
    "candidate_loci.py",
)
_spec = importlib.util.spec_from_file_location("candidate_loci", _SCRIPT)
candidate_loci = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(candidate_loci)


def domtbl_row(orf, profile, domain_score, full_score, env_from=10, env_to=80):
    """One hmmsearch --domtblout data row.

    Column order matters and is easy to get wrong: read_hits takes the domain
    score from field 14 and the envelope from fields 20/21, while the decoy
    reader takes the full-sequence score from field 8.
    """
    return (
        f"{orf} - 300 {profile} PF00001 240 1e-50 {full_score} 0.1 1 1 "
        f"1e-54 1e-50 {domain_score} 0.1 3 238 41 279 {env_from} {env_to} 0.95 -\n"
    )


class CandidateLociGate(unittest.TestCase):
    HEADER = "# target name accession tlen query name accession qlen E-value score bias\n"

    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.addCleanup(self.dir.cleanup)
        # Two ORFs on one contig, well apart so they stay separate loci.
        self.faa = self.write(
            "p.faa",
            ">ctg1_1 # 1000 # 1300 # 1 # ID=1_1;partial=00\n"
            "MMMM\n"
            ">ctg1_2 # 50000 # 50300 # 1 # ID=1_2;partial=00\n"
            "MMMM\n",
        )
        self.lengths = self.write("len.tsv", "ctg1\t200000\n")
        self.classes = self.write(
            "classes.tsv", "profile_id\tbaltimore_class\nviral_coat\tVII\nviral_rt\tVII\n"
        )

    def write(self, name, text):
        path = os.path.join(self.dir.name, name)
        with open(path, "w") as handle:
            handle.write(text)
        return path

    def run_loci(self, hits, decoys=None, min_margin=10.0):
        out = {
            "table": os.path.join(self.dir.name, "loci.tsv"),
            "bed": os.path.join(self.dir.name, "loci.bed"),
            "rejected": os.path.join(self.dir.name, "rej.tsv"),
        }
        args = type(
            "Args",
            (),
            {
                "hits": self.write("hits.tbl", self.HEADER + hits),
                "proteins": self.faa,
                "lengths": self.lengths,
                "profile_classes": self.classes,
                "decoys": self.write("dec.tbl", self.HEADER + decoys) if decoys else None,
                "min_margin": min_margin,
                "sample_id": "S1",
                "species": "Fragaria vesca",
                "taxid": "57918",
                "assembly_accession": "GCA_9",
                "arm": "assembly",
                "flank": 20000,
                "out_bed": out["bed"],
                "out_flanks": None,
                "out_table": out["table"],
                "out_rejected": out["rejected"],
            },
        )()
        candidate_loci.run_loci(args)
        return out

    @staticmethod
    def rows(path):
        with open(path) as handle:
            lines = [line.rstrip("\n").split("\t") for line in handle if line.strip()]
        head = lines[0]
        return [dict(zip(head, line)) for line in lines[1:]]

    def test_a_hallmark_beating_its_decoy_survives(self):
        out = self.run_loci(
            hits=domtbl_row("ctg1_1", "viral_coat", 80.0, 85.0),
            decoys=domtbl_row("ctg1_1", "gypsy_rt", 20.0, 25.0),
        )
        kept = self.rows(out["table"])
        self.assertEqual([row["profile_id"] for row in kept], ["viral_coat"])
        self.assertEqual(self.rows(out["rejected"]), [])

    def test_a_hallmark_losing_to_its_decoy_is_gated_away(self):
        out = self.run_loci(
            hits=domtbl_row("ctg1_1", "viral_rt", 60.0, 65.0),
            decoys=domtbl_row("ctg1_1", "gypsy_rt", 58.0, 62.0),
        )
        self.assertEqual(self.rows(out["table"]), [])
        rejected = self.rows(out["rejected"])
        self.assertEqual(len(rejected), 1)
        self.assertEqual(rejected[0]["profile_id"], "viral_rt")
        # 60.0 domain score vs the decoy's 62.0 full-sequence score
        self.assertAlmostEqual(float(rejected[0]["margin"]), -2.0)

    def test_a_decoy_on_a_different_orf_does_not_gate_a_locus(self):
        # The whole point of the fix this guards: a strong host retroelement
        # 49 kb away must not reject a hallmark, even though a 20 kb flank
        # either side means the two windows nearly touch.
        out = self.run_loci(
            hits=domtbl_row("ctg1_1", "viral_coat", 80.0, 85.0),
            decoys=domtbl_row("ctg1_2", "gypsy_rt", 400.0, 450.0),
        )
        self.assertEqual([row["profile_id"] for row in self.rows(out["table"])], ["viral_coat"])

    def test_without_a_decoy_library_nothing_is_gated(self):
        out = self.run_loci(hits=domtbl_row("ctg1_1", "viral_rt", 5.0, 6.0))
        self.assertEqual(len(self.rows(out["table"])), 1)

    def test_rejected_loci_are_recorded_not_discarded(self):
        hits = domtbl_row("ctg1_1", "viral_rt", 30.0, 35.0) + domtbl_row(
            "ctg1_2", "viral_coat", 90.0, 95.0
        )
        decoys = domtbl_row("ctg1_1", "gypsy_rt", 50.0, 55.0)
        out = self.run_loci(hits=hits, decoys=decoys)
        self.assertEqual([row["profile_id"] for row in self.rows(out["table"])], ["viral_coat"])
        self.assertEqual([row["orf"] for row in self.rows(out["rejected"])], ["ctg1_1"])


class MergeHitsTracksItsOrf(unittest.TestCase):
    def test_the_orf_follows_the_best_scoring_hit(self):
        # Two overlapping hits from different ORFs merge into one locus.  The
        # margin is measured on the ORF carrying the locus's best hit, so if
        # `orf` kept pointing at the first hit of the group the gate would
        # compare one ORF's hallmark against another ORF's decoys.
        hits = [
            {
                "seq_id": "ctg1",
                "orf": "ctg1_1",
                "strand": "+",
                "hit_start": 1000,
                "hit_end": 2000,
                "profile_id": "weak",
                "bitscore": 20.0,
                "evalue": 1e-5,
            },
            {
                "seq_id": "ctg1",
                "orf": "ctg1_2",
                "strand": "+",
                "hit_start": 1500,
                "hit_end": 2500,
                "profile_id": "strong",
                "bitscore": 90.0,
                "evalue": 1e-30,
            },
        ]
        loci = candidate_loci.merge_hits(iter(hits))
        self.assertEqual(len(loci), 1)
        self.assertEqual(loci[0]["profile_id"], "strong")
        self.assertEqual(loci[0]["orf"], "ctg1_2")


if __name__ == "__main__":
    unittest.main()
