"""Indexed VCF/BAM regressions for allele nomination and fragment-level evidence."""
from contextlib import ExitStack
from pathlib import Path
import sys
import tempfile
import unittest

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
import mosaic_snv as mosaic


class FragmentEvidenceTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def write_vcf(self, name, records):
        header = pysam.VariantHeader()
        header.contigs.add("chr1", length=500)
        header.formats.add("GT", 1, "String", "Genotype")
        header.formats.add("AD", "R", "Integer", "Allele depths")
        header.formats.add("GQ", 1, "Integer", "Genotype quality")
        ids = ("child",) if name == "M2" else mosaic.ROLES
        for sample in ids:
            header.add_sample(sample)
        path = self.root / (name + ".vcf.gz")
        with pysam.VariantFile(str(path), "wz", header=header) as out:
            for start, alts, genotypes in records:
                row = out.new_record(contig="chr1", start=start, alleles=("A", *alts))
                for sid, (gt, ad) in zip(ids, genotypes):
                    row.samples[sid]["GT"] = gt
                    row.samples[sid]["AD"] = ad
                    if name != "M2":
                        row.samples[sid]["GQ"] = 30
                out.write(row)
        pysam.tabix_index(str(path), preset="vcf", force=True)
        return path

    def test_allele_specific_discovery_and_source_precedence(self):
        het = ((0, 1), (40, 40))
        ref = ((0, 0), (80, 0))
        multi_ref = ((0, 0), (80, 0, 0))
        high_m2 = ((0, 1), (27, 37))
        inputs = {
            "M2": [(10, ("AT", "C"), [((0, 2), (12, 54, 34))]),
                   (20, ("T",), [high_m2]), (30, ("T",), [high_m2]),
                   (40, ("T",), [het]), (50, ("T",), [het])],
            "DV": [(30, ("T",), [het, ref, ref]), (40, ("T",), [het, het, ref]),
                   (50, ("T",), [het, het, ref]),
                   (60, ("T", "C"), [((1, 2), (0, 40, 40)), ((0, 1), (40, 40, 0)), multi_ref])],
            "HC": [(50, ("T",), [het, ref, ref]),
                   (70, ("C", "T"), [((0, 2), (36, 0, 44)), multi_ref, multi_ref])],
        }
        with ExitStack() as stack:
            streams = [(name, stack.enter_context(pysam.VariantFile(str(self.write_vcf(name, rows)))))
                       for name, rows in inputs.items()]
            selected, anchors = mosaic.read_inputs("chr1", 0, 500, streams, mosaic.ROLES, 500, mosaic.HET_RHO)
        by_allele = {(pos, alt): data for (pos, _, alt), data in selected}
        self.assertEqual({key: data.nominations() for key, data in by_allele.items()}, {
            (10, "C"): ["M2"], (30, "T"): ["DV"], (50, "T"): ["HC", "M2"],
            (60, "C"): ["DV"], (70, "T"): ["HC"],
        })
        self.assertEqual(by_allele[30, "T"].mutect_status, "above_child_af_cutoff")
        self.assertEqual(by_allele[50, "T"].family_states, {"DV": "inherited", "HC": "candidate"})
        self.assertEqual(by_allele[70, "T"].mutect_status, "absent")
        self.assertEqual(anchors[0][70], ("A", "T"))
        self.assertNotIn(60, anchors[0])  # a 1/2 genotype cannot be a ref/alternate marker

    def make_read(self, name, start, cigar, length, bases, flag=0):
        read = pysam.AlignedSegment()
        read.query_name = name
        seq = list("A" * length)
        for q, base in bases.items():
            seq[q] = base
        read.query_sequence = "".join(seq)
        read.flag = flag
        read.mapping_quality = 60
        read.reference_id = 0
        read.reference_start = start
        read.cigarstring = cigar
        read.query_qualities = pysam.qualitystring_to_array("I" * length)
        read.set_tag("RG", "lib")
        return read

    def observations(self, records, pos, marker=None):
        path = self.root / "reads.bam"
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 500}],
                  "RG": [{"ID": "lib", "SM": "child"}]}
        pairs = {}
        for record in records:
            if record.is_paired:
                pairs.setdefault(record.query_name, []).append(record)
        for first, second in pairs.values():
            first.next_reference_id = second.next_reference_id = 0
            first.next_reference_start, second.next_reference_start = second.reference_start, first.reference_start
            first.template_length = max(first.reference_end, second.reference_end) - first.reference_start
            second.template_length = -first.template_length
        with pysam.AlignmentFile(str(path), "wb", header=header) as out:
            for record in sorted(records, key=lambda r: r.reference_start):
                out.write(record)
        pysam.index(str(path))
        with pysam.AlignmentFile(str(path), "rb") as src:
            return mosaic.evidence_at_sites(src, "chr1", [pos], {pos: marker})[pos]

    def test_soft_clips_on_either_end_do_not_hide_alignment_end_bias(self):
        records = [self.make_read(f"ref{i}", 180, "41M", 41, {}) for i in range(52)]
        for i in range(4):
            records.append(self.make_read(f"left{i}", 198, "30S40M", 70, {32: "T"}))
            records.append(self.make_read(f"right{i}", 163, "40M30S", 70, {37: "T"}, flag=16))
        obs = self.observations(records, 200)
        child = mosaic.measurements(obs, "A", "T", None)
        parent = mosaic.measurements({k: v for k, v in obs.items() if v[0] == "A"}, "A", "T", None)
        self.assertEqual((child["alt"], child["alt_end"]), (8, 8))
        self.assertEqual(mosaic.classify([child, parent, parent]), ("child_mosaic", "REVIEW", "read_context"))

    def test_mate_phase_can_demote_or_promote_a_parent_call(self):
        def unphased(alt_fragments):
            bases = {i: ("T" if i < alt_fragments else "A", 35, 20, i % 2 == 0, 60, 0, "")
                     for i in range(80)}
            return mosaic.measurements(bases, "A", "T", None)

        child, mother = unphased(40), unphased(0)
        marker = (175, ("C", "G"))
        for n_alt, third, before, after in [(21, 0, ("paternal_mosaic", "PASS"), ("inherited", "REJECT")),
                                             (28, 8, ("paternal_mosaic", "REVIEW"), ("paternal_mosaic", "PASS"))]:
            with self.subTest(n_alt=n_alt, third_haplotype_fragments=third):
                records = []
                for i in range(76):
                    allele = "T" if i < n_alt else "A"
                    anchor = "C" if i < n_alt + third else "G"
                    first, second = (99, 147) if i % 2 == 0 else (83, 163)
                    records.append(self.make_read(str(i), 80, "41M", 41, {20: allele}, flag=first))
                    records.append(self.make_read(str(i), 155, "41M", 41, {20: anchor}, flag=second))
                obs = self.observations(records, 100, marker)
                for link, expected in [(None, before), (marker, after)]:
                    parent = mosaic.measurements(obs, "A", "T", link)
                    self.assertEqual(mosaic.classify([child, parent, mother])[:2], expected)

    def test_mate_only_markers_and_discordant_overlapping_mates(self):
        pairs = [("T", "C")] * 3 + [("A", "C")] * 3 + [("A", "G")] * 3
        records = []
        for i, (allele, marker) in enumerate(pairs):
            records.append(self.make_read(str(i), 80, "41M", 41, {20: allele}, flag=99))
            records.append(self.make_read(str(i), 155, "41M", 41, {20: marker}, flag=147))
        for name, first, second in (("marker_conflict", {20: "T", 95: "C"}, {20: "T", 95: "G"}),
                                     ("site_conflict", {20: "T", 95: "C"}, {20: "A", 95: "C"})):
            records.append(self.make_read(name, 80, "110M", 110, first, flag=99))
            records.append(self.make_read(name, 80, "110M", 110, second, flag=147))
        anchor = (175, ("C", "G"))
        obs = self.observations(records, 100, anchor)
        carrier = mosaic.measurements(obs, "A", "T", anchor)
        self.assertEqual(obs["lib", "marker_conflict"][6], "")
        self.assertEqual(obs["lib", "site_conflict"], ("!",))
        self.assertEqual((carrier["dp"], carrier["alt"], carrier["phase"]), (10, 4, "partial_haplotype"))


if __name__ == "__main__":
    unittest.main()
