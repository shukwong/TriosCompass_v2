"""Verify chromosome shards cover every selected reference base in index order."""

import gzip
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from small_variant_intervals import chromosome_groups, fasta_group_names


class ChromosomeGroupsTests(unittest.TestCase):
    def write_index(self, names):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        fai = Path(directory.name) / "ref.fa.fai"
        fai.write_text("".join(f"{name}\t{n}\t0\t80\t81\n" for n, name in enumerate(names, 1)))
        return fai

    def test_auxiliary_contigs_stay_in_index_order_and_cover_the_whole_reference(self):
        fai = self.write_index(["leading", "chr2", "chr2_alt", "chr1", "trailing"])
        groups = chromosome_groups(fai)
        self.assertEqual(list(groups.items()), [
            ("chr2", [("leading", 1), ("chr2", 2), ("chr2_alt", 3)]),
            ("chr1", [("chr1", 4), ("trailing", 5)]),
        ])
        self.assertEqual(list(chromosome_groups(fai, ["chr1", "chr2_alt"]).values()),
                         [[("chr2_alt", 3)], [("chr1", 4)]])

    def test_reference_with_nonstandard_sequence_names(self):
        fai = self.write_index(["scaffold_B", "scaffold_A"])
        self.assertEqual(list(chromosome_groups(fai).values()),
                         [[("scaffold_B", 1)], [("scaffold_A", 2)]])

    def test_compressed_fasta_headers_match_index_order_for_restricted_runs(self):
        names = ["leading", "chr2", "chr2_alt", "chr1", "trailing"]
        fai = self.write_index(names)
        fasta = fai.with_suffix(".gz")
        with gzip.open(fasta, "wt") as out:
            for name in names:
                out.write(f">{name} description\nACT\n")
        for requested in ([], ["chr1", "chr2_alt"]):
            self.assertEqual(fasta_group_names(fasta, requested),
                             tuple(chromosome_groups(fai, requested)))
