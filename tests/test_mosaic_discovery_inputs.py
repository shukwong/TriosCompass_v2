"""Indexed input regressions for padded alleles and per-sample phase markers."""
from contextlib import ExitStack
from pathlib import Path
import sys
import tempfile
import unittest

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
import mosaic_snv as mosaic


class DiscoveryInputTests(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.directory = Path(work.name)

    def classify_inputs(self, records, start=0, end=400, marker_vetoes=None):
        header = ("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=400>\n"
                  '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                  '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
                  '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
                  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
        with ExitStack() as stack:
            readers = []
            for source, lines in records.items():
                samples = mosaic.ROLES[:1] if source == "M2" else mosaic.ROLES
                vcf = self.directory / (source + ".vcf")
                with vcf.open("w") as out:
                    out.write(header + "\t".join(samples) + "\n")
                    for pos, ref, alt, *calls in lines:
                        fmt = "GT:AD:GQ" if any(c.count(":") == 2 for c in calls) else "GT:AD"
                        out.write("\t".join(["chr1", str(pos), ".", ref, alt, ".", ".", ".", fmt, *calls]) + "\n")
                indexed = pysam.tabix_index(str(vcf), preset="vcf", force=True)
                readers.append((source, stack.enter_context(pysam.VariantFile(indexed))))
            selected, anchors = mosaic.read_inputs("chr1", start, end, readers, mosaic.ROLES, 400, mosaic.HET_RHO,
                                                   marker_vetoes=marker_vetoes)
        return dict(selected), anchors

    def test_single_substitution_in_padded_record_owns_normalized_core(self):
        # Both records have an indel as the first ALT. Preserve the second ALT's AD.
        records = {"M2": [(100, "AT", "A,GT", "0/2:60,0,20"),
                          (100, "ATC", "A,ACC", "0/2:60,0,20")],
                   "HC": [(100, "ATC", "A,ACC", "0/2:41,0,39:20", "0/0:80,0,0:30", "0/0:70,0,0:30")]}
        first, _ = self.classify_inputs(records, 0, 100)
        second, anchors = self.classify_inputs(records, 100, 200)
        self.assertEqual(list(first), [(99, "A", "G")])
        self.assertEqual(list(second), [(100, "T", "C")])
        self.assertEqual(second[100, "T", "C"].nominations(), ["HC", "M2"])
        self.assertEqual(anchors[0][100], ("T", "C"))
        for alt in ("A", "GGC", "ATC", "<NON_REF>"):
            self.assertIsNone(mosaic.normalized_snv(99, "ATC", alt))

    def test_conflicting_genotypes_are_sample_specific_and_ignore_no_calls(self):
        het, ref, hom, missing = "0/1:40,40:20", "0/0:80,0:30", "1/1:0,80:30", "./.:.,.:."
        records = {"DV": [(60, "A", "C", het, het, het), (70, "A", "C", het, ref, ref),
                          (80, "A", "C", het, ref, ref), (90, "AT", "GT", het, ref, ref)],
                   "HC": [(60, "A", "C", ref, hom, missing),
                          (70, "A", "C", het, ref, ref), (70, "A", "G", ref, ref, ref),
                          (80, "A", "G", het, ref, ref), (90, "A", "G", ref, ref, ref)]}
        for streams in (records, dict(reversed(records.items()))):
            _, (child, father, mother) = self.classify_inputs(streams)
            self.assertNotIn(59, child)  # heterozygous vs homozygous reference
            self.assertNotIn(59, father)  # heterozygous vs homozygous alternate
            self.assertEqual(mother[59], ("A", "C"))  # second caller has no genotype
            self.assertEqual(child[69], ("A", "C"))  # split sibling ALT has dosage zero
            self.assertNotIn(79, child)  # distinct heterozygous ALT in each caller
            self.assertNotIn(89, child)  # homozygous conflict across padded representations

    def test_veto_reasons_preserve_position_sample_and_caller(self):
        valid, missing = "0/1:20,20:30", "./.:.,.:."
        records = {"DV": [(10, "A", "T", valid, valid, valid),
                          (185, "A", "T", valid, valid, valid),
                          (186, "A", "T", valid, valid, valid)],
                   "HC": [(10, "A", "T", "0/1:18,1:8", "0/1:45,2:30", missing),
                          (185, "A", "T", "0/0:40,0:60", missing, missing),
                          (186, "A", "AT", valid, missing, missing)]}
        for streams in (records, dict(reversed(records.items()))):
            vetoes = []
            _, (child, father, mother) = self.classify_inputs(streams, marker_vetoes=vetoes)
            self.assertEqual(set(child), set())
            self.assertEqual(set(father), {184, 185})
            self.assertEqual(set(mother), {9, 184, 185})
            self.assertEqual(vetoes[0][9], {"HC.low_depth", "HC.allele_balance"})
            self.assertEqual(vetoes[1][9], {"HC.allele_balance"})
            self.assertEqual(vetoes[2], {})
            self.assertEqual(mosaic.nearby_vetoes(35, sorted(vetoes[0]), vetoes[0]),
                             "10=HC.allele_balance,HC.low_depth|185=HC.competing_genotype|186=HC.overlapping_non_snv")
            # Own position is excluded. Both sides of the 150 bp interval are inclusive.
            self.assertEqual(mosaic.nearby_vetoes(9, sorted(vetoes[0]), vetoes[0]), ".")

    def test_one_confident_caller_suffices_when_all_called_genotypes_and_depths_agree(self):
        high, low, unknown = "0/1:40,40:20", "0/1:40,40:19", "0/1:40,40:."
        nocall, skewed = "./.:.,.:.", "0/1:70,10:99"
        records = {"DV": [(10, "A", "T", low, unknown, low), (20, "A", "T", low, high, unknown),
                          (30, "A", "T", high, unknown, low)],
                   "HC": [(10, "A", "T", high, high, unknown), (20, "A", "T", low, skewed, unknown),
                          (30, "A", "T", nocall, nocall, skewed)]}
        for streams in (records, dict(reversed(records.items()))):
            vetoes = []
            _, anchors = self.classify_inputs(streams, marker_vetoes=vetoes)
            self.assertEqual([set(markers) for markers in anchors], [{9, 29}, {9}, set()])
            self.assertEqual(vetoes[0][19], {"DV.low_gq", "HC.low_gq"})
            self.assertEqual(vetoes[1][19], {"HC.allele_balance"})
            self.assertEqual(vetoes[1][29], {"DV.missing_gq"})
            self.assertEqual(vetoes[2][9], {"DV.low_gq", "HC.missing_gq"})
            self.assertEqual(vetoes[2][19], {"DV.missing_gq", "HC.missing_gq"})
            self.assertIn("HC.allele_balance", vetoes[2][29])

    def test_rescued_marker_does_not_override_z5_for_a_third_haplotype(self):
        # Only HC supplies a confident father marker. Eight REF fragments
        # share the marker haplotype with ALT, as in the third-haplotype null.
        nocall = "./.:.,.:."
        records = {"DV": [(201, "C", "G", nocall, "0/1:27,49:9", nocall)],
                   "HC": [(201, "C", "G", nocall, "0/1:27,49:99", nocall)]}
        _, (_, anchors, _) = self.classify_inputs(records)
        marker = mosaic.nearest_anchor(100, sorted(anchors), anchors)
        self.assertEqual(marker, (200, ("C", "G")))

        def measure(pairs, link=None):
            reads = {i: (b, 35, 18, i % 2 == 0, 60, 1, phase) for i, (b, phase) in enumerate(pairs)}
            return mosaic.measurements(reads, "A", "T", link)

        child = measure([("T", "")] * 40 + [("A", "")] * 40)
        mother = measure([("A", "")] * 80)
        for alt, expected_z3 in ((28, "REVIEW"), (19, "PASS")):
            father = measure([("T", "C")] * alt + [("A", "C")] * 8 + [("A", "G")] * (68 - alt), marker)
            trio = [child, father, mother]
            self.assertEqual(father["phase"], "partial_haplotype")
            self.assertEqual(mosaic.classify(trio)[1], "PASS")
            self.assertEqual(mosaic.classify(trio, min_parent_balance_z=3)[1], expected_z3)
            self.assertEqual(mosaic.classify(trio, min_parent_balance_z=5),
                             ("paternal_mosaic", "REVIEW", "parent_balance_z_below_minimum"))

    def test_reference_mapq_uses_only_usable_reference_fragments(self):
        observations = {i: (base, 30, 20, True, mapq, 0, "") for i, (base, mapq) in
                        enumerate([("A", 40), ("A", 51), ("A", 50), ("C", 35), ("G", 60)])}
        observations[5] = ("!",)
        result = mosaic.measurements(observations, "A", "C", None)
        self.assertEqual((result["ref"], result["ref_mapq"], result["alt_mapq"]), (3, 50, 35))
        self.assertEqual(mosaic.measurements(observations, "T", "C", None)["ref_mapq"], ".")

    def test_unavailable_mapq_is_excluded_from_counts_and_medians(self):
        observations = {i: (base, 35, 20, True, mapq, 0, "") for i, (base, mapq) in
                        enumerate([("A", 255), ("A", 60), ("C", 255), ("C", 40)])}
        mixed = mosaic.measurements(observations, "A", "C", None)
        self.assertEqual((mixed["dp"], mixed["ref"], mixed["alt"]), (2, 1, 1))
        self.assertEqual((mixed["ref_mapq"], mixed["alt_mapq"]), (60, 40))
        unknown = mosaic.measurements({0: observations[0], 2: observations[2]}, "A", "C", None)
        self.assertEqual((unknown["dp"], unknown["ref"], unknown["alt"]), (0, 0, 0))
        self.assertEqual((unknown["ref_mapq"], unknown["alt_mapq"]), (".", 0))
        self.assertEqual(mosaic.measurements(observations, "A", "T", None)["alt_mapq"], 0)

    def test_mutect_explicit_zero_cannot_nominate_but_missing_ad_is_distinct(self):
        records = {"M2": [(31, "A", "C,G", "0/1:75,5,0"), (32, "A", "T", "0/0:0,0"),
                          (33, "A", "G", "0/1:.,."), (34, "A", "C,G", "0/1:75,5,0")],
                   "HC": [(34, "A", "G", "0/1:40,40", "0/0:80,0", "0/0:80,0")]}
        sites, _ = self.classify_inputs(records)
        self.assertEqual(set(sites), {(30, "A", "C"), (32, "A", "G"), (33, "A", "C"), (33, "A", "G")})
        rescued = sites[33, "A", "G"]
        self.assertEqual(rescued.nominations(), ["HC"])
        self.assertEqual(rescued.mutect_status, "zero_alt_support")
        self.assertEqual(sites[32, "A", "G"].mutect_status, "eligible")

    def test_matching_genotypes_need_usable_balanced_ad_from_each_called_source(self):
        het, skewed, low_depth = "0/1:40,40:20", "0/1:70,10:30", "0/1:4,4:30"
        missing, unknown_ad = "./.:.,.:.", "0/1:.,.:30"
        records = {"DV": [(61, "A", "C", het, het, het), (71, "A", "C", het, het, het)],
                   "HC": [(61, "A", "C", skewed, low_depth, missing),
                          (71, "A", "C", het, unknown_ad, het)]}
        for streams in (records, dict(reversed(records.items()))):
            _, (child, father, mother) = self.classify_inputs(streams)
            self.assertNotIn(60, child)
            self.assertNotIn(60, father)
            self.assertIn(60, mother)
            self.assertIn(70, child)
            self.assertNotIn(70, father)
            self.assertIn(70, mother)

    def test_non_snv_votes_block_only_carriers_and_overlapping_marker_positions(self):
        het, ref, missing = "0/1:40,40:20", "0/0:80,0:30", "./.:.,.:."
        records = {"DV": [(77, "A", "C", het, het, het), (78, "T", "G", het, het, het),
                          (79, "G", "C", het, het, het), (80, "A", "C", het, het, het),
                          (101, "A", "T", het, het, het), (102, "C", "G", het, het, het),
                          (103, "G", "C", het, het, het), (120, "G", "C", het, het, het),
                          (130, "A", "C", het, het, het), (140, "A", "C", het, het, het)],
                   "HC": [(77, "ATG", "A", het, ref, missing),
                          (101, "ACGT", "ACAGT", ref, het, ref),
                          (120, "G", "*", ref, ref, het),
                          (130, "A", "C,AT", "0/1:40,40,0:30", "0/2:40,0,40:30", "0/1:40,40,0:30")],
                   "M2": [(140, "A", "AT", het)]}
        expected = set(pos - 1 for pos, *_ in records["DV"])
        for streams in (records, dict(reversed(records.items()))):
            _, (child, father, mother) = self.classify_inputs(streams)
            self.assertEqual(set(child), expected - {76, 77, 78})
            self.assertEqual(set(father), expected - {101, 129})
            self.assertEqual(set(mother), expected - {119})

        # The left side of the deletion is outside the padded fetch interval.
        # An indexed VCF still returns the overlapping REF record.
        boundary = {"DV": [(222, "T", "G", het, het, het)],
                    "HC": [(1, "A" + "T" * 225, "A", het, ref, ref)]}
        _, (child, father, _) = self.classify_inputs(boundary, 370, 399)
        self.assertNotIn(221, child)
        self.assertIn(221, father)


if __name__ == "__main__":
    unittest.main()
